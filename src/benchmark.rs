//! Benchmark variant-called VCFs against GIAB truth sets using hap.py.
//!
//! Run metadata (patient, sequencer, capture kit, depth) is extracted from VCF filenames,
//! so files must be named using the conventions established in [`crate::fastqbaid2020`].
use crate::check_deps;
use crate::giab;
use crate::resolve_fasta;
use crate::run::{run_from_filename, run_to_string, Run};
use crate::setup::{Config, TruthConfig}; //, RealConfig, SilicoConfig, filter_available_runs};
use glob::glob;
use polars::lazy::prelude::*;
use polars::prelude::*;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use std::collections::HashMap;
use std::error::Error;
use std::fs::create_dir_all;
use std::path::{Path, PathBuf};
use std::process::Command;

/// Files needed for happy
struct HappyRunSetup {
    prefix: String,
    query_vcf: PathBuf,
    query_bed: PathBuf,
    truth_vcf: PathBuf,
    truth_bed: PathBuf,
    /// hap.py `--gender`. Only set for custom truth: GIAB v4.2.1 is autosomal, but v5.0q has
    /// chrX/Y and hap.py does not predict the sex correctly from it.
    gender: Option<&'static str>,
}

/// Analyze VCFs derived from config against their truth VCF with hap.py, then merge results.
/// Real patient VCFs use GIAB as truth; the silico VCF uses the `_success.vcf.gz` from setup.
pub fn analyze(
    conf: &Config,
    input_dir: PathBuf,
    output_dir: PathBuf,
) -> Result<(), Box<dyn Error>> {
    check_deps(vec!["rtg", "hap.py"]);
    create_dir_all(&output_dir)?;
    let fasta = resolve_fasta(&conf.fasta)?;
    let rtg_fasta = match &conf.rtg_fasta {
        Some(path) => resolve_fasta(path)?,
        None => fasta.clone(),
    };
    let sdf = fasta_to_sdf(&rtg_fasta)?;
    let runs = runs_to_analyze(&input_dir)?;
    let candidates = runs.len();
    let queue: Vec<HappyRunSetup> = runs
        .into_iter()
        .filter_map(|(run, vcf)| run_to_happy(run, vcf, &conf.capture, &conf.truth))
        .collect();
    let matched = queue.len();

    download_missing(&queue);

    let results: Vec<bool> = queue
        .into_par_iter()
        .filter_map(|item| {
            validate_files(&[
                &item.query_vcf,
                &item.query_bed,
                &item.truth_vcf,
                &item.truth_bed,
            ])
            .map(|_| item)
        })
        .map(|item| {
            happy_vcfeval(
                &item.truth_vcf,
                &item.truth_bed,
                &item.query_vcf,
                &item.query_bed,
                &output_dir,
                &fasta,
                &sdf,
                &item.prefix,
                item.gender,
            )
        })
        .collect();
    let validated = results.len();
    let happy_failures = results.into_iter().filter(|success| !success).count();

    merge_summaries(output_dir, candidates, matched, validated, happy_failures)?;
    Ok(())
}

/// For all VCFs in a directory matching the filenaming scheme in `crate::run`, find a corresponding `Run`
fn runs_to_analyze(input_dir: &Path) -> Result<Vec<(Run, PathBuf)>, Box<dyn Error>> {
    let pattern = format!("{}/**/*.vcf.gz", input_dir.display());
    let candidates: Vec<PathBuf> = glob(&pattern)?.into_iter().filter_map(|p| p.ok()).collect();
    log::debug!("Found {} compressed vcf", candidates.len());
    if candidates.len() == 0 {
        return Err(format!("No .vcf.gz found in {} !", input_dir.display()).into());
    }
    let runs: Vec<(Run, PathBuf)> = candidates
        .into_iter()
        .filter_map(|p| {
            let filename = p.file_name().map(PathBuf::from)?;
            let run = run_from_filename(&filename)?;
            Some((run, p))
        })
        .collect();
    if runs.len() == 0 {
        return Err(format!("No VCF matches the filenaming scheme !").into());
    }
    log::info!("{} runs to analyze", runs.len());
    Ok(runs)
}

/// For a run, find reference VCF and capture for happy
fn run_to_happy(
    run: Run,
    query_vcf: PathBuf,
    captures: &HashMap<String, String>,
    truth: &HashMap<giab::Patient, TruthConfig>,
) -> Option<HappyRunSetup> {
    match run.silico {
        Some(_) => silico_run_to_happy(run, query_vcf, captures)
            .map_err(|e| log::warn!("{e}"))
            .ok(),
        None => real_run_to_happy(run, query_vcf, captures, truth)
            .map_err(|e| log::warn!("{e}"))
            .ok(),
    }
}

/// Derive a unique hap.py output prefix from a query VCF's own filename.
///
/// `run_to_string` is not unique if there are 2 VCFs with the same basename, one with .vcf.gx and one with .filtered.vcf.gz
fn happy_prefix(query_vcf: &Path) -> Result<String, Box<dyn Error>> {
    query_vcf
        .file_name()
        .and_then(|n| n.to_str())
        .map(|n| n.trim_end_matches(".vcf.gz").to_string())
        .ok_or_else(|| format!("invalid query VCF filename: {:?}", query_vcf).into())
}

/// For a GIAB run, find reference data: custom truth from the config if set, GIAB v4.2.1 otherwise
fn real_run_to_happy(
    run: Run,
    query_vcf: PathBuf,
    captures: &HashMap<String, String>,
    truth: &HashMap<giab::Patient, TruthConfig>,
) -> Result<HappyRunSetup, Box<dyn Error>> {
    let patient = run
        .sample
        .parse::<giab::Patient>()
        .map_err(|_| format!("unknown GIAB patient: {}", run.sample))?;
    let (truth_vcf, truth_bed, gender) = match truth.get(&patient) {
        Some(t) => (t.vcf.clone(), t.bed.clone(), Some(patient.gender())),
        None => (giab::vcf_path(&patient), giab::bed_path(&patient), None),
    };
    let query_bed = captures
        .get(&run.capture)
        .map(PathBuf::from)
        .ok_or_else(|| {
            format!(
                "capture '{}' not found in config [capture] section",
                run.capture
            )
        })?;
    Ok(HappyRunSetup {
        prefix: happy_prefix(&query_vcf)?,
        query_vcf,
        query_bed,
        truth_vcf,
        truth_bed,
        gender,
    })
}

/// Support fastq generation with simuscop
/// For silico run, the reference vcf has the same name as the output VCF in data/exp_raw
/// For varben, output vcf is `HG002_hiseq4000_agilent-col6a1_50x_varben.vcf.gz`, reference VCF is `data/exp_raw/HG002_hiseq4000_agilent-col6a1_50x_varben.vcf.gz`
/// For simuscop, output vcf is `nopatient_hiseq4000_agilent-col6a1_50x_simuscop.vcf.gz`, reference VCF is `data/exp_raw/nopatient_hiseq4000_agilent-col6a1_50x_simuscop.vcf.gz`
/// There is no truth_bed, we simply use the capture
fn silico_run_to_happy(
    run: Run,
    query_vcf: PathBuf,
    captures: &HashMap<String, String>,
) -> Result<HappyRunSetup, Box<dyn Error>> {
    let truth_vcf = PathBuf::from("data/exp_raw").join(format!("{}.vcf.gz", run_to_string(&run)));
    if !truth_vcf.exists() {
        return Err(format!("reference VCF {} not found", truth_vcf.display()).into());
    }
    let query_bed = captures
        .get(&run.capture)
        .map(PathBuf::from)
        .ok_or_else(|| {
            format!(
                "capture '{}' not found in config [capture] section",
                run.capture
            )
        })?;
    let truth_bed = query_bed.clone();
    Ok(HappyRunSetup {
        prefix: happy_prefix(&query_vcf)?,
        query_vcf,
        query_bed,
        truth_vcf,
        truth_bed,
        gender: None,
    })
}

// /// Extract the filename stem from a BAM URL or local path (strips directory and `.bam`).
// fn bam_stem(bam: &str) -> String {
//     let filename = if bam.starts_with("http://") || bam.starts_with("https://") {
//         bam.split('/').last().unwrap_or(bam).to_string()
//     } else {
//         let path = PathBuf::from(bam);
//         path.file_name()
//             .and_then(|s| s.to_str())
//             .unwrap_or(bam)
//             .to_string()
//     };
//     filename.trim_end_matches(".bam").to_string()
// }

/// Derive the variant caller name from a hap.py prefix, i.e. whatever the query VCF's filename
/// carries after the `SAMPLE_SEQUENCER_CAPTURE_DEPTH{_SILICO}` run portion (see `crate::run`).
///
/// E.g. for `HG002_hiseq4000_agilent_50x.haplotypecaller.vcf.gz`, `run_to_string` yields
/// `HG002_hiseq4000_agilent_50x` and this returns `Some("haplotypecaller")`. Returns `None` when
/// there is nothing left, e.g. bare silico truth VCFs named exactly after their run.
fn variant_caller_from_prefix(prefix: &str, run: &Run) -> Option<String> {
    let rest = prefix.strip_prefix(&run_to_string(run))?;
    let caller = rest.trim_start_matches(['.', '_']);
    (!caller.is_empty()).then(|| caller.to_string())
}

/// Columns of hap.py summaries which can be empty
const FLOAT_COLUMNS: [&str; 8] = [
    "METRIC.Recall",
    "METRIC.Precision",
    "METRIC.Frac_NA",
    "METRIC.F1_Score",
    "TRUTH.TOTAL.TiTv_ratio",
    "QUERY.TOTAL.TiTv_ratio",
    "TRUTH.TOTAL.het_hom_ratio",
    "QUERY.TOTAL.het_hom_ratio",
];

/// Merge all hap.py summary CSVs in output_dir into a single merged.csv with run metadata columns.
fn merge_summaries(
    output_dir: PathBuf,
    candidates: usize,
    matched: usize,
    validated: usize,
    happy_failures: usize,
) -> Result<(), Box<dyn Error>> {
    let pattern = format!("{}/*.summary.csv", output_dir.display());

    let dfs: Vec<LazyFrame> = glob(&pattern)?
        .flatten()
        .map(|path| -> Result<LazyFrame, Box<dyn Error>> {
            let run =
                run_from_filename(&path).ok_or("Failed to extract run from summary filename")?;
            // `run_from_filename` only matches the SAMPLE_SEQUENCER_CAPTURE_DEPTH{_SILICO}
            let prefix = path
                .file_name()
                .and_then(|n| n.to_str())
                .and_then(|n| n.strip_suffix(".summary.csv"))
                .ok_or("Failed to derive prefix from summary filename")?
                .to_string();
            let variant_caller = variant_caller_from_prefix(&prefix, &run).unwrap_or_default();
            Ok(CsvReadOptions::default()
                .with_has_header(true)
                .try_into_reader_with_file_path(Some(path))?
                .finish()?
                .lazy()
                // A column without any value (e.g. F1 when there is no true positive) is read
                // as String, which cannot be concatenated with the other summaries
                .with_columns(FLOAT_COLUMNS.map(|c| col(c).cast(DataType::Float64)))
                .with_column(lit(prefix).alias("prefix"))
                .with_column(lit(run.sample).alias("patient"))
                .with_column(lit(run.capture.to_string()).alias("capture"))
                .with_column(lit(run.sequencer.to_string()).alias("sequencer"))
                .with_column(lit(run.depth.to_string()).alias("depth"))
                .with_column(lit(run.silico.unwrap_or_default().to_string()).alias("silico"))
                .with_column(lit(variant_caller).alias("variant_caller")))
        })
        .collect::<Result<_, _>>()?;

    if dfs.is_empty() {
        return Err(format!(
            "No summary CSVs found in {} with {happy_failures} failures.
             {candidates} run(s) matched the filenaming scheme, \
             {matched} had a truth VCF/capture, {validated} had results",
            output_dir.display()
        )
        .into());
    }

    let mut merged = concat(dfs, UnionArgs::default())?.collect()?;
    let out_file = output_dir.join("merged.csv");
    let mut file = std::fs::File::create(out_file.clone())?;
    CsvWriter::new(&mut file).finish(&mut merged)?;
    println!("Merged results in {:?}", out_file);
    Ok(())
}

/// Generate a SDF index from FASTA for hap.py (stored alongside the FASTA file).
fn fasta_to_sdf(fasta: &PathBuf) -> Result<PathBuf, Box<dyn Error>> {
    let sdf = fasta.with_extension("sdf");
    if sdf.join("mainIndex").exists() {
        log::debug!("{} already exists", sdf.display());
    } else if sdf.exists() {
        return Err(format!(
            "SDF directory {} exists but is incomplete; remove it and retry",
            sdf.display()
        )
        .into());
    } else {
        Command::new("rtg")
            .arg("format")
            .arg(fasta)
            .arg("-o")
            .arg(&sdf)
            .status()
            .map_err(|e| format!("Failed to execute rtg format: {e}"))?;
    }
    Ok(sdf)
}

/// Runs hap.py for one item. Returns `true` if a summary CSV already existed or was produced.
fn happy_vcfeval(
    truth_vcf: &PathBuf,
    truth_bed: &PathBuf,
    query_vcf: &PathBuf,
    query_bed: &PathBuf,
    output_dir: &PathBuf,
    fasta: &PathBuf,
    sdf: &PathBuf,
    prefix: &str,
    gender: Option<&str>,
) -> bool {
    let out = output_dir.join(prefix);
    if out.with_extension("summary.csv").exists() {
        println!("Summary file already exists, skipping");
        return true;
    }

    // println!("Processing {:?}", query_vcf);
    let status = Command::new("hap.py")
        .args([
            truth_vcf.to_str().unwrap(),
            query_vcf.to_str().unwrap(),
            "--false-positives",
            truth_bed.to_str().unwrap(),
            "--target-regions",
            query_bed.to_str().unwrap(),
            "--reference",
            fasta.to_str().unwrap(),
            "--engine=vcfeval",
            "--engine-vcfeval-template",
            sdf.to_str().unwrap(),
            "--threads",
            "1",
            "-o",
            out.to_str().unwrap(),
        ])
        .args(gender.map(|g| ["--gender", g]).into_iter().flatten())
        .status()
        .expect("Failed to run hap.py");

    if !status.success() {
        eprintln!("hap.py failed for {:?}", query_vcf);
        return false;
    }
    true
}

/// Download missing GIAB truth VCF (.vcf.gz + .tbi) and BED for every real run in the queue.
/// Silico runs are skipped — their truth VCF is produced by the setup step.
/// Custom truth files are skipped too, as they are provided by the user.
fn download_missing(items: &[HappyRunSetup]) {
    log::debug!("Downloading GIAB missing VCF/BEDs if needed");
    for item in items {
        let Some(patient) = giab::patient_from_filename(&item.truth_vcf) else {
            continue;
        };
        if item.truth_vcf != giab::vcf_path(&patient) {
            continue;
        }
        crate::setup::download_giab_run(&patient);
    }
}

fn validate_files(paths: &[&PathBuf]) -> Option<()> {
    if let Some(missing) = paths.iter().find(|p| !p.exists()) {
        log::warn!("Missing {}, skipping analysis", missing.display());
        return None;
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(silico: Option<&str>) -> Run {
        Run {
            sample: "HG002".to_string(),
            sequencer: "hiseq4000".to_string(),
            capture: "agilent".to_string(),
            depth: 50,
            silico: silico.map(str::to_string),
        }
    }

    #[test]
    fn merge_summaries_with_empty_f1() {
        let dir = std::env::temp_dir().join(format!("sherloxome-merge-{}", std::process::id()));
        create_dir_all(&dir).unwrap();
        let header = "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,FP.gt,FP.al,METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score,TRUTH.TOTAL.TiTv_ratio,QUERY.TOTAL.TiTv_ratio,TRUTH.TOTAL.het_hom_ratio,QUERY.TOTAL.het_hom_ratio";
        for (caller, row) in [
            ("strelka", "SNP,PASS,10,0,10,5,5,0,0,0,0.0,0.0,0.0,,2.0,2.0,1.5,1.5"),
            ("deepvariant", "SNP,PASS,10,9,1,9,0,0,0,0,0.9,1.0,0.0,0.947,2.0,2.0,1.5,1.5"),
        ] {
            let file = dir.join(format!("HG002_novaseq_agilent_75x.{caller}.summary.csv"));
            std::fs::write(file, format!("{header}\n{row}\n")).unwrap();
        }
        let result = merge_summaries(dir.clone(), 2, 2, 2, 0).map_err(|e| e.to_string());
        let merged = std::fs::read_to_string(dir.join("merged.csv"));
        std::fs::remove_dir_all(&dir).unwrap();
        result.unwrap();
        let merged = merged.unwrap();
        assert_eq!(merged.lines().count(), 3);
        assert!(merged.contains("0.947"));
    }

    #[test]
    fn custom_truth_overrides_giab() {
        let conf: Config = toml::from_str(
            r#"
            fasta = "chm13.fa"
            [capture]
            agilent = "agilent.bed"
            [truth.HG002]
            vcf = "t2t.vcf.gz"
            bed = "t2t.bed"
            "#,
        )
        .unwrap();
        let happy = |run| {
            real_run_to_happy(run, PathBuf::from("q.vcf.gz"), &conf.capture, &conf.truth).unwrap()
        };

        let custom = happy(run(None));
        assert_eq!(custom.truth_vcf, PathBuf::from("t2t.vcf.gz"));
        assert_eq!(custom.truth_bed, PathBuf::from("t2t.bed"));
        assert_eq!(custom.gender, Some("male"));

        let mut other = run(None);
        other.sample = "HG003".to_string();
        let default = happy(other);
        assert_eq!(default.truth_vcf, giab::vcf_path(&giab::Patient::HG003));
        assert_eq!(default.truth_bed, giab::bed_path(&giab::Patient::HG003));
        assert_eq!(default.gender, None);
    }

    #[test]
    fn variant_caller_from_prefix_real_run() {
        let prefix = "HG002_hiseq4000_agilent_50x.haplotypecaller";
        assert_eq!(
            variant_caller_from_prefix(prefix, &run(None)),
            Some("haplotypecaller".to_string())
        );
    }

    #[test]
    fn variant_caller_from_prefix_silico_run() {
        let prefix = "HG002_hiseq4000_agilent_50x_varben.haplotypecaller";
        assert_eq!(
            variant_caller_from_prefix(prefix, &run(Some("varben"))),
            Some("haplotypecaller".to_string())
        );
    }

    #[test]
    fn variant_caller_from_prefix_no_caller() {
        let prefix = "HG002_hiseq4000_agilent_50x";
        assert_eq!(variant_caller_from_prefix(prefix, &run(None)), None);
    }
}
