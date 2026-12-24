use assert_cmd::prelude::*;
use std::fs;
use std::path::Path;
use std::process::Command;
use tempfile::TempDir;

/// Run a full assembly into `output_dir`, then re-run with `exist` and the same output
/// dir, asserting both succeed and the final assembly is identical.
fn run_and_checkpoint(
    test_input: &Path,
    extra_args: &[&str],
) -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    // First run: full assembly
    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg(test_input.to_str().unwrap())
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20");
    for a in extra_args {
        cmd.arg(a);
    }
    cmd.assert().success();

    let first_assembly = fs::read_to_string(output_dir.join("assembly_primary.fa"))?;

    // Second run: resume from checkpoints via "exist"
    let mut cmd2 = Command::cargo_bin("myloasm")?;
    cmd2.arg("exist")
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20");
    for a in extra_args {
        cmd2.arg(a);
    }
    cmd2.assert().success();

    let second_assembly = fs::read_to_string(output_dir.join("assembly_primary.fa"))?;

    assert_eq!(
        first_assembly, second_assembly,
        "Assembly output changed between full run and checkpoint resume"
    );

    Ok(())
}

#[test]
fn test_missing_input() -> Result<(), Box<dyn std::error::Error>> {
    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.assert().failure();
    Ok(())
}

#[test]
fn test_nanopore_basic_run_2kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    let test_input = Path::new("tests/reads/2kb_plas.fq");

    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg(test_input.to_str().unwrap())
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20"); // Use fewer threads for testing

    cmd.assert().success();

    // Check output directory exists and contains expected files
    assert!(output_dir.exists());
    assert!(output_dir.join("assembly_primary.fa").exists());

    //Check the assembly file has > 1.8kb and <2kb and has only one contig
    let assembly_file = output_dir.join("assembly_primary.fa");
    let assembly_content = fs::read_to_string(&assembly_file)?;
    let contigs: Vec<&str> = assembly_content
        .lines()
        .filter(|line| line.starts_with('>'))
        .collect();
    println!("Contigs found: {:?}", contigs);
    assert_eq!(
        contigs.len(),
        1,
        "Expected 1 contig, found {}",
        contigs.len()
    );
    let contig_length = assembly_content
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect::<String>()
        .len();
    assert!(
        contig_length > 1800 && contig_length < 2000,
        "Expected contig length between 1800 and 2000, found {}",
        contig_length
    );

    Ok(())
}

#[test]
fn test_nanopore_basic_run_48kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    let test_input = Path::new("tests/reads/40kb_plas.fq");

    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg(test_input.to_str().unwrap())
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20"); // Use fewer threads for testing

    cmd.assert().success();

    // Check output directory exists and contains expected files
    assert!(output_dir.exists());
    assert!(output_dir.join("assembly_primary.fa").exists());

    //Check the assembly file has > 1.8kb and <2kb and has only one contig
    let assembly_file = output_dir.join("assembly_primary.fa");
    let assembly_content = fs::read_to_string(&assembly_file)?;
    let contigs: Vec<&str> = assembly_content
        .lines()
        .filter(|line| line.starts_with('>'))
        .collect();
    println!("Contigs found: {:?}", contigs);
    assert_eq!(
        contigs.len(),
        1,
        "Expected 1 contig, found {}",
        contigs.len()
    );
    let contig_length = assembly_content
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect::<String>()
        .len();
    assert!(
        contig_length > 40000 && contig_length < 60000,
        "Expected contig length between 40000 and 60000, found {}",
        contig_length
    );

    Ok(())
}

// ── Checkpoint / "exist" tests ────────────────────────────────────────────────

/// Full run → exist resume produces identical assembly (2 kb plasmid).
#[test]
fn test_exist_checkpoint_2kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    run_and_checkpoint(Path::new("tests/reads/2kb_plas.fq"), &[])
}

/// Full run → exist resume produces identical assembly (48 kb plasmid).
#[test]
fn test_exist_checkpoint_48kb_plasmid() -> Result<(), Box<dyn std::error::Error>> {
    run_and_checkpoint(Path::new("tests/reads/40kb_plas.fq"), &[])
}

/// Verify that passing "exist" without a prior run (no binary_temp) exits with failure.
#[test]
fn test_exist_without_prior_run_fails() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg("exist")
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("4");
    cmd.assert().failure();
    Ok(())
}

#[test]
fn test_nanopore_basic_run_48kb_plasmid_fasta() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");

    let test_input = Path::new("tests/reads/40kb_plas.fa");

    let mut cmd = Command::cargo_bin("myloasm")?;
    cmd.arg(test_input.to_str().unwrap())
        .arg("-o")
        .arg(output_dir.to_str().unwrap())
        .arg("-t")
        .arg("20"); // Use fewer threads for testing

    cmd.assert().success();

    // Check output directory exists and contains expected files
    assert!(output_dir.exists());
    assert!(output_dir.join("assembly_primary.fa").exists());

    //Check the assembly file has > 1.8kb and <2kb and has only one contig
    let assembly_file = output_dir.join("assembly_primary.fa");
    let assembly_content = fs::read_to_string(&assembly_file)?;
    let contigs: Vec<&str> = assembly_content
        .lines()
        .filter(|line| line.starts_with('>'))
        .collect();
    println!("Contigs found: {:?}", contigs);
    Ok(())
}

fn fasta_records(path: &Path) -> Vec<(String, String)> {
    let mut records = Vec::new();
    for line in fs::read_to_string(path).unwrap().lines() {
        match line.strip_prefix('>') {
            Some(header) => records.push((header.to_string(), String::new())),
            None => records.last_mut().unwrap().1.push_str(line),
        }
    }
    records
}

#[test]
fn test_curation() -> Result<(), Box<dyn std::error::Error>> {
    if !myloasm::curation::minimap2_is_installed() {
        eprintln!("minimap2 is not installed; skipping");
        return Ok(());
    }
    let reads = Path::new("tests/reads/2kb_plas.fq");
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("assembled");
    Command::cargo_bin("myloasm")?
        .arg(reads)
        .arg("-o")
        .arg(&output_dir)
        .args(&["-t", "4", "--curate"])
        .assert()
        .success();

    // A correct assembly is not changed.
    let primary = fs::read_to_string(output_dir.join("assembly_primary.fa"))?;
    let curated = fs::read_to_string(output_dir.join("assembly_primary_curated.fa"))?;
    assert!(!primary.is_empty());
    assert_eq!(primary, curated);

    // Append sequence that is in no read to the contig. It is taken out again.
    let contig = fasta_records(&output_dir.join("assembly_primary.fa")).remove(0).1;
    let mut state = 1u64;
    let foreign: String = (0..3000)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 60) as usize & 3] as char
        })
        .collect();
    let assembly = temp_dir.path().join("wrong.fa");
    fs::write(&assembly, format!(">wrong some text\n{contig}{foreign}\n"))?;
    Command::cargo_bin("myloasm")?
        .arg(reads)
        .arg("--curate-assembly")
        .arg(&assembly)
        .arg("-o")
        .arg(temp_dir.path())
        .args(&["-t", "4"])
        .assert()
        .success();
    let curated = fasta_records(&temp_dir.path().join("wrong_curated.fa"));
    assert_eq!(curated.len(), 1);
    let (header, seq) = &curated[0];
    assert_eq!(header, &format!("wrong_1-{} some text", seq.len()));
    assert!(seq.len().abs_diff(contig.len()) < 20);
    let removed = fasta_records(&temp_dir.path().join("curation/removed_sequences.fa"));
    assert_eq!(
        format!("{}{}", seq, removed[0].1),
        format!("{contig}{foreign}")
    );
    Ok(())
}

#[test]
fn test_curation_without_minimap2() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = TempDir::new()?;
    let output_dir = temp_dir.path().join("output");
    Command::cargo_bin("myloasm")?
        .arg("tests/reads/2kb_plas.fq")
        .arg("-o")
        .arg(&output_dir)
        .arg("--curate")
        .env("PATH", temp_dir.path())
        .assert()
        .failure();
    // It stops before the assembly starts.
    assert!(!output_dir.exists());
    Ok(())
}
