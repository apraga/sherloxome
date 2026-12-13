//! Setup data before the pipeline for either real patients or insilico data:
//! - download all reference FASTQ for real patients and BED in a directory.
//! - generate in silico FASTQ from clinvar data [`crate::silico`] by either
//!   - inserting variants into a real BAM
//!   - generatingfFASTQ directly from a list of variants (simuscop)
//! - generate a samplesheet for sarek.
//!
//! At least one configuration should be set (real patients or insilico data)

use crate::baid2020::{Capture, Sequencer};
use crate::baid2020::{available, real_row};
use crate::download_blocking;
use crate::giab::{Patient, bed_url, tbi_url, vcf_url};
use crate::giab::{bed_filename, tbi_path, vcf_filename};
use crate::resolve_fasta;
use crate::run::Run;
use crate::silico::*;
use itertools::iproduct;
use serde::Deserialize;
use std::collections::{HashMap, HashSet};
use std::error::Error;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

/// Configuration file for the user definig which GIAB data and which in silico data
#[derive(Deserialize, Debug)]
pub struct Config {
    pub fasta: String,
    /// Reference used only for `rtg format` when benchmarking (vcfeval's SDF template).
    /// Defaults to `fasta`. Useful to point at a smaller reference (e.g. a single
    /// chromosome) to avoid formatting the full genome, since `rtg format` copies
    /// the whole sequence to disk, unlike hap.py's `--reference` which just needs
    /// a `.fai` alongside the matching contigs.
    pub rtg_fasta: Option<String>,
    real: Option<RealConfig>,
    silico: Option<SilicoConfig>,
    pub capture: HashMap<String, String>,
    /// Custom truth files per patient, e.g. for another reference than GRCh38.
    /// Patients not listed here use GIAB v4.2.1 (GRCh38).
    #[serde(default)]
    pub truth: HashMap<Patient, TruthConfig>,
}

/// Local truth VCF and BED (high-confidence regions) for a patient
#[derive(Deserialize, Debug)]
pub struct TruthConfig {
    pub vcf: PathBuf,
    pub bed: PathBuf,
}

impl Config {
    pub fn validate(&self) -> Result<(), Box<dyn Error>> {
        let mut required: Vec<String> = Vec::new();
        if let Some(real) = &self.real {
            required.extend(real.captures.iter().map(|c| c.to_string()));
        }
        if let Some(silico) = &self.silico {
            required.push(silico.capture.clone());
        }
        let missing: Vec<String> = required
            .into_iter()
            .filter(|name| !self.capture.contains_key(name))
            .collect();
        if !missing.is_empty() {
            return Err(format!(
                "Missing required captures in [capture] section: {}",
                missing.join(", ")
            )
            .into());
        }
        Ok(())
    }
}

#[derive(Deserialize, Debug)]
pub struct RealConfig {
    pub patients: Vec<Patient>,
    pub sequencers: Vec<Sequencer>,
    pub captures: Vec<Capture>,
    pub depths: Vec<u32>,
}

pub struct SamplesheetRow {
    pub patient: String,
    pub sample: String,
    pub lane: u8,
    pub fastq_1: String,
    pub fastq_2: String,
    /// Capture kit this row belongs to (key into `Config::capture`). Sarek only accepts a
    /// single `--intervals` BED per run, so rows must be split one samplesheet per capture
    /// kit rather than mixed together.
    pub capture: String,
}

/// Write one `samplesheet-{capture}.csv` per capture kit found in `rows`, in the current
/// directory. Splitting by capture kit is required because a single sarek run only accepts
/// one `--intervals` BED, so samples using different capture kits cannot share a run.
fn write_samplesheet(rows: Vec<SamplesheetRow>) -> Result<(), Box<dyn Error>> {
    let mut by_capture: HashMap<String, Vec<SamplesheetRow>> = HashMap::new();
    for r in rows {
        by_capture.entry(r.capture.clone()).or_default().push(r);
    }
    for (capture, rows) in by_capture {
        let mut file = File::create(format!("samplesheet-{capture}.csv"))?;
        writeln!(file, "patient,sample,lane,fastq_1,fastq_2")?;
        for r in rows {
            writeln!(
                file,
                "{},{},{},{},{}",
                r.patient, r.sample, r.lane, r.fastq_1, r.fastq_2
            )?;
        }
    }
    Ok(())
}
/// Do the cartesian product of the runs select by the user
fn candidate_runs(real: &RealConfig) -> HashSet<Run> {
    iproduct!(
        &real.patients,
        &real.sequencers,
        &real.captures,
        &real.depths
    )
    .map(|(p, s, c, d)| Run {
        sample: format!("{}", *p),
        sequencer: (*s).to_string(),
        capture: (*c).to_string(),
        depth: *d,
        silico: None,
    })
    .collect::<HashSet<Run>>()
}

/// For all fastq corresponding to real patients, only keep the one where we actually have data
fn filter_available_runs(real: &RealConfig) -> HashSet<Run> {
    let runs_candidates = candidate_runs(&real);

    println!(
        "You asked for {} runs ({:?} patients x {} kits x {} depths x {} sequencers)",
        runs_candidates.len(),
        real.patients.len(),
        real.captures.len(),
        real.depths.len(),
        real.sequencers.len(),
    );
    let runs_available = available();
    // Filter only available runs
    let runs: HashSet<Run> = runs_candidates
        .intersection(&runs_available)
        .cloned()
        .collect();
    println!("Only {:} are available", runs.len());
    runs
}

/// Download reference VCF and BED for the patients present in the given runs.
pub fn download_giab_run(patient: &Patient) {
    let out_dir = PathBuf::from("data/ref");
    std::fs::create_dir_all(&out_dir).expect("Could not create directory");
    let vcf = out_dir.join(vcf_filename(patient));
    let bed = out_dir.join(bed_filename(patient));
    download_blocking(&vcf_url(patient), &vcf);
    download_blocking(&tbi_url(patient), &tbi_path(patient));
    download_blocking(&bed_url(patient), &bed);
}

fn download_giab_runs(runs: &HashSet<Run>) {
    let patients: HashSet<Patient> = runs
        .iter()
        .map(|r| {
            r.sample
                .parse::<Patient>()
                .expect("Failed to convert sample to patient")
        })
        .collect();
    for p in patients {
        download_giab_run(&p);
    }
}

/// Main entry point for the `setup` subcommand.
///
/// Depending on what is present in `conf`, downloads GIAB data and/or generates
/// in silico controls, then writes one `samplesheet-{capture}.csv` per capture kit.
///
/// This is [`prepare`], every simuscop/varben run of the configuration then [`samplesheet`].
/// Each step is also available on its own, to spread the runs over a job array.
pub fn setup(conf: Config) -> Result<(), Box<dyn Error>> {
    let mut rows: Vec<SamplesheetRow> = Vec::new();
    if conf.real.is_none() && conf.silico.is_none() {
        return Err("Nothing to do: config must have at least one of [real] or [silico]".into());
    }

    if let Some(real) = &conf.real {
        log::debug!("Real patients selected");
        rows.extend(prepare_real(real));
    }

    if let Some(silico) = &conf.silico {
        log::debug!("Silico patients selected");
        let capture_str = &silico.capture;
        let bed = silico_bed(&conf, silico)?;
        let fasta = resolve_fasta(&conf.fasta)?;
        let rows_silico = generate_controls(silico, bed, capture_str, fasta)?;
        rows.extend(rows_silico);
    }
    write_samplesheet(rows)?;
    Ok(())
}

/// Download the reference files of real patients and return their samplesheet rows
fn prepare_real(real: &RealConfig) -> Vec<SamplesheetRow> {
    let runs = filter_available_runs(real);
    download_giab_runs(&runs);
    runs.iter().map(real_row).collect()
}

fn silico_config(conf: &Config) -> Result<&SilicoConfig, Box<dyn Error>> {
    conf.silico
        .as_ref()
        .ok_or_else(|| "config has no [silico] section".into())
}

/// The capture BED clinvar variants are sampled from
fn silico_bed(conf: &Config, silico: &SilicoConfig) -> Result<PathBuf, Box<dyn Error>> {
    conf.capture
        .get(&silico.capture)
        .map(PathBuf::from)
        .ok_or_else(|| "no BED for silico capture".into())
}

/// `setup prepare`: everything the runs share, done once before them.
///
/// - download the reference files of real patients
/// - for silico data, sample clinvar (and dbSNP for each simuscop capture kit) and make sure
///   the reference FASTA (and its BWA index for varben) exist
///
/// `profiles` and `bams` are the simuscop and varben runs to prepare for, defaulting to those
/// of the configuration (`[silico.simuscop] profiles` and `[silico.varben] bam_files`).
pub fn prepare(
    conf: &Config,
    profiles: &[PathBuf],
    bams: &[PathBuf],
) -> Result<(), Box<dyn Error>> {
    if conf.real.is_none() && conf.silico.is_none() {
        return Err("Nothing to do: config must have at least one of [real] or [silico]".into());
    }
    if let Some(real) = &conf.real {
        prepare_real(real);
    }
    if let Some(silico) = &conf.silico {
        let (captures, bams): (Vec<String>, Vec<PathBuf>) =
            if profiles.is_empty() && bams.is_empty() {
                (
                    match &silico.simuscop {
                        Some(simuscop) => simuscop.runs()?.into_iter().map(|s| s.capture).collect(),
                        None => Vec::new(),
                    },
                    silico
                        .varben
                        .iter()
                        .flat_map(|v| v.bam_files.clone())
                        .collect(),
                )
            } else {
                (
                    profiles
                        .iter()
                        .map(|p| SimuscopRun::from_profile(p).map(|s| s.capture))
                        .collect::<Result<_, _>>()?,
                    bams.to_vec(),
                )
            };
        if captures.is_empty() && bams.is_empty() {
            return Err(
                "Nothing to prepare: add a [silico.simuscop] or [silico.varben] section, or pass --profile/--bam"
                    .into(),
            );
        }
        let bed = silico_bed(conf, silico)?;
        let fasta = resolve_fasta(&conf.fasta)?;
        prepare_controls(silico, bed, &silico.capture, &fasta, &captures, &bams)?;
    }
    Ok(())
}

/// `setup simuscop`: generate the FASTQ of a single profile. Needs `setup prepare` beforehand.
/// Capture kit and coverage come from the profile filename.
pub fn simuscop(conf: &Config, profile: &Path) -> Result<(), Box<dyn Error>> {
    let silico = silico_config(conf)?;
    let simuscop = SimuscopRun::from_profile(profile)?;
    let bed = silico_bed(conf, silico)?;
    let fasta = resolve_fasta(&conf.fasta)?;
    let row = generate_simuscop(silico, &silico.capture, &bed, &fasta, &simuscop)?;
    log::info!("Generated {}", row.fastq_1);
    Ok(())
}

/// `setup varben`: insert variants in a single BAM. Needs `setup prepare` beforehand.
/// Capture kit comes from the BAM filename.
pub fn varben(conf: &Config, bam: &Path) -> Result<(), Box<dyn Error>> {
    let silico = silico_config(conf)?;
    let fasta = resolve_fasta(&conf.fasta)?;
    let row = generate_varben_single(silico, &silico.capture, &fasta, &bam.to_path_buf())?;
    log::info!("Generated {}", row.fastq_1);
    Ok(())
}

/// `setup samplesheet`: write the samplesheets of the real patients of the configuration and
/// of every silico FASTQ found in the silico output directory.
pub fn samplesheet(conf: &Config) -> Result<(), Box<dyn Error>> {
    let mut rows: Vec<SamplesheetRow> = Vec::new();
    if let Some(real) = &conf.real {
        rows.extend(filter_available_runs(real).iter().map(real_row));
    }
    if let Some(silico) = &conf.silico {
        rows.extend(silico_rows_from_disk(&silico_outdir(silico))?);
    }
    if rows.is_empty() {
        return Err(
            "No FASTQ found for the samplesheet: run `setup simuscop`/`setup varben` first".into(),
        );
    }
    write_samplesheet(rows)
}

/// Build a samplesheet row for an in silico sample.
pub fn silico_row(silico_type: &str, capture: &str, fq1: PathBuf, fq2: PathBuf) -> SamplesheetRow {
    let fq1_str = fq1
        .clone()
        .into_os_string()
        .into_string()
        .expect("Unable to confvert fastq 1 to string");
    let fq2_str = fq2
        .into_os_string()
        .into_string()
        .expect("Unable to confvert fastq 2 to string");
    let sample = fq1
        .file_stem()
        .unwrap()
        .to_os_string()
        .into_string()
        .unwrap()
        .replace("_1.fq", "");

    return SamplesheetRow {
        patient: format!("silico-{}", silico_type),
        lane: 1,
        sample: sample,
        fastq_1: fq1_str,
        fastq_2: fq2_str,
        capture: capture.to_string(),
    };
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::baid2020::{Capture, Sequencer};
    use crate::giab::Patient;

    fn make_real(captures: Vec<Capture>) -> RealConfig {
        RealConfig {
            patients: vec![Patient::HG002],
            sequencers: vec![Sequencer::Novaseq],
            captures,
            depths: vec![50],
        }
    }

    fn make_silico(capture: &str) -> SilicoConfig {
        SilicoConfig {
            capture: capture.to_string(),
            clinvar: None,
            nb_variants: None,
            outdir: None,
            simuscop: None,
            varben: None,
        }
    }

    fn config(
        real: Option<RealConfig>,
        silico: Option<SilicoConfig>,
        captures: &[(&str, &str)],
    ) -> Config {
        Config {
            fasta: String::new(),
            rtg_fasta: None,
            real,
            silico,
            capture: captures
                .iter()
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect(),
            truth: HashMap::new(),
        }
    }

    fn row(capture: &str, sample: &str) -> SamplesheetRow {
        SamplesheetRow {
            patient: sample.to_string(),
            sample: sample.to_string(),
            lane: 1,
            fastq_1: format!("{sample}_1.fq.gz"),
            fastq_2: format!("{sample}_2.fq.gz"),
            capture: capture.to_string(),
        }
    }

    /// `write_samplesheet` writes to the current directory, so this test moves into a
    /// dedicated temp dir. Cargo runs unit tests in parallel within the same process, but
    /// no other test in this crate touches the current directory, so this is safe in practice.
    #[test]
    fn write_samplesheet_splits_by_capture() {
        let dir = std::env::temp_dir().join("write_samplesheet_splits_by_capture");
        std::fs::create_dir_all(&dir).unwrap();
        let original = std::env::current_dir().unwrap();
        std::env::set_current_dir(&dir).unwrap();

        let result = write_samplesheet(vec![
            row("agilent", "HG002_novaseq_agilent_50x"),
            row("idt", "HG002_novaseq_idt_50x"),
            row("agilent", "HG003_novaseq_agilent_50x"),
        ]);

        let agilent = std::fs::read_to_string("samplesheet-agilent.csv");
        let idt = std::fs::read_to_string("samplesheet-idt.csv");
        std::env::set_current_dir(original).unwrap();

        assert!(result.is_ok());
        let agilent = agilent.expect("missing samplesheet-agilent.csv");
        assert!(agilent.contains("HG002_novaseq_agilent_50x"));
        assert!(agilent.contains("HG003_novaseq_agilent_50x"));
        assert!(!agilent.contains("idt"));
        let idt = idt.expect("missing samplesheet-idt.csv");
        assert!(idt.contains("HG002_novaseq_idt_50x"));
    }

    #[test]
    fn accepts_empty_config() {
        assert!(config(None, None, &[]).validate().is_ok());
    }

    #[test]
    fn rejects_real_with_missing_capture() {
        let conf = config(
            Some(make_real(vec![Capture::Agilent, Capture::Idt])),
            None,
            &[("agilent", "agilent.bed")],
        );
        let msg = conf.validate().unwrap_err().to_string();
        assert!(msg.contains("idt"), "expected idt in error: {msg}");
    }

    #[test]
    fn accepts_real_with_all_captures_present() {
        let conf = config(
            Some(make_real(vec![Capture::Agilent, Capture::Idt])),
            None,
            &[("agilent", "agilent.bed"), ("idt", "idt.bed")],
        );
        assert!(conf.validate().is_ok());
    }

    #[test]
    fn rejects_silico_with_missing_capture() {
        let conf = config(None, Some(make_silico("agilent-col6a1")), &[]);
        let msg = conf.validate().unwrap_err().to_string();
        assert!(
            msg.contains("agilent-col6a1"),
            "expected agilent-col6a1 in error: {msg}"
        );
    }

    #[test]
    fn accepts_silico_with_custom_capture() {
        let conf = config(
            None,
            Some(make_silico("agilent-col6a1")),
            &[("agilent-col6a1", "col6a1.bed")],
        );
        assert!(conf.validate().is_ok());
    }

    /// Regression test for config/schema drift: every shipped config.toml must still parse
    /// against `Config` and pass validation. Catches breakage like a renamed field (e.g.
    /// `[silico.varben] bam_file` -> `bam_files`) that a doc-only fix would miss, since these
    /// run in CI unit tests on every push, not just in the (slower, less frequent) pipeline CI.
    ///
    /// Paths are resolved from `CARGO_MANIFEST_DIR` rather than the process's current
    /// directory: `write_samplesheet_splits_by_capture` (like this test, run concurrently by
    /// default) temporarily `set_current_dir`s away and back, which — being a process-wide,
    /// not per-thread, piece of state — would otherwise make this test flaky depending on
    /// scheduling.
    #[test]
    fn shipped_configs_parse_and_validate() {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        for path in [
            "config.toml",
            "conf/config-giab-ci.toml",
            "conf/config-simuscop-ci.toml",
            "conf/config-varben-ci.toml",
        ] {
            let full_path = root.join(path);
            let content = std::fs::read_to_string(&full_path).expect(path);
            let conf: Config = toml::from_str(&content).expect(path);
            conf.validate().expect(path);
        }
    }
}
