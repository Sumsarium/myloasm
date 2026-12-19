use crate::cli::*;
use crate::constants::CIRC_STRICT_STRING;
use crate::constants::ID_THRESHOLD_ITERS;
use crate::constants::POLISHED_CONTIGS_NAME;
use crate::graph::GraphNode;
use crate::polishing::consensus2::join_circular_ends;
use crate::gpu_poa::GpuPoa;
use crate::polishing::consensus2::PoaConsensusBuilder;
use crate::polishing::consensus2::PreparedWindow;
//use crate::small_genomes;
use crate::seeding::*;
use crate::types::*;
use crate::unitig::*;
use fxhash::FxHashMap;
//use rust_htslib::bam::header::HeaderRecord;
//use rust_htslib::bam::{Header, HeaderView};
use rayon::prelude::*;
use rust_lapper::Interval;
use std::fs::File;
use std::io::BufWriter;
use std::io::Write;
use std::path::Path;

/// Polishing work for one contig is roughly proportional to the number of aligned read
/// bases it holds. Used to group contigs so that several can be polished at once without
/// holding more read sequence in memory than the single heaviest contig already needs.
fn polishing_weight(contig: &UnitigNode) -> u64 {
    match contig.mapping_info.max_alignment_boundaries.as_ref() {
        Some(lapper) => lapper
            .iter()
            .map(|iv| (iv.stop.saturating_sub(iv.start)) as u64)
            .sum(),
        None => 0,
    }
}

/// Polishes one contig. Returns the FASTA header (without '>') and sequence, or `None`
/// when the contig is skipped. Window-level work inside a contig stays parallel; calling
/// this from several rayon tasks at once lets small contigs fill idle threads.
fn polish_contig(
    contig: &UnitigNode,
    final_graph: &UnitigGraph,
    twin_reads: &[TwinRead],
    args: &Cli,
) -> Option<(String, Vec<u8>)> {
    let poa_cons_builder = fill_builder(contig, twin_reads, args)?;
    log::trace!("Starting POA consensus for u{} ...", contig.node_id);
    let cons = poa_cons_builder.spoa_blocks();
    finalize_contig(contig, final_graph, cons, args)
}

/// Collects the aligned read slices of every polishing window of `contig`.
fn fill_builder(
    contig: &UnitigNode,
    twin_reads: &[TwinRead],
    args: &Cli,
) -> Option<PoaConsensusBuilder> {
    log::trace!("Processing alignments for u{} ...", contig.node_id);
    let boundaries = contig.mapping_info.max_alignment_boundaries.as_ref()?;
    if boundaries.len() == 1 {
        return None;
    }
    let mut poa_cons_builder = PoaConsensusBuilder::new(
        contig.base_seq().len(),
        format!("u{}", contig.node_id),
        contig
            .base_seq()
            .iter()
            .map(|x| bits_to_ascii(x as u8))
            .collect::<Vec<u8>>(),
        args,
    );
    poa_cons_builder.generate_breakpoints(405, 205);
    let mut mapping_boundaries = boundaries
        .iter()
        .collect::<Vec<&Interval<u32, SmallTwinOl>>>();

    poa_cons_builder.process_mapping_boundaries(&mut mapping_boundaries, twin_reads);
    drop(mapping_boundaries);
    Some(poa_cons_builder)
}

/// Joins window consensuses into the contig, closes circular contigs and builds the header.
fn finalize_contig(
    contig: &UnitigNode,
    final_graph: &UnitigGraph,
    cons: Vec<Vec<u8>>,
    args: &Cli,
) -> Option<(String, Vec<u8>)> {
    let mut final_seq = Vec::with_capacity(cons.iter().map(|c| c.len()).sum());
    for consensus in cons {
        final_seq.extend(consensus);
    }

    let mut circ_string = "circular-no".to_string();

    if let Some(circ_edge_id) = contig.get_circular_edge() {
        let edge = final_graph.edges[circ_edge_id].as_ref().unwrap();
        join_circular_ends(
            &mut final_seq,
            edge.overlap.overlap_len_bases,
            edge.overlap.hang1,
            edge.overlap.hang2,
            &format!("u{}", &contig.node_id),
            args,
        );
        let avg_cov = contig
            .min_read_depth_multi
            .unwrap_or([0.; ID_THRESHOLD_ITERS])
            .iter()
            .map(|x| *x)
            .sum::<f64>()
            / ID_THRESHOLD_ITERS as f64;

        if contig.is_circular_strict() && (avg_cov > 5.5 || final_seq.len() > 1_000_000) {
            circ_string = CIRC_STRICT_STRING.to_string();
        } else if contig.has_circular_walk() {
            circ_string = "circular-possibly".to_string();
        }
    }

    //small_genomes::fix_multimers(&contig, &twin_reads, &mut final_seq, args);

    if final_seq.len() == 0 {
        log::debug!(
            "Contig u{} has no sequence after polishing, skipping...",
            contig.node_id
        );
        return None;
    }

    let depths = contig.min_read_depth_multi.unwrap_or([0., 0., 0.]);
    let depth_string = format!("{}-{}-{}", depths[0], depths[1], depths[2]);
    let kmer_mult = kmer_multiplicity(&final_seq);
    let duplicate_status;
    if kmer_mult < 1.10 {
        duplicate_status = "no";
    } else if kmer_mult < 1.50 {
        duplicate_status = "possibly";
    } else {
        duplicate_status = "yes";
    }

    let header = format!(
        "u{}ctg_len-{}_{}_depth-{}_duplicated-{} mult={:.2}",
        contig.node_id,
        final_seq.len(),
        circ_string,
        depth_string,
        duplicate_status,
        kmer_mult
    );
    Some((header, final_seq))
}

const POLISH_WINDOW_STEP: usize = 405;
/// Target number of windows per GPU call (batches below ~400 windows run at half speed).
const GPU_GROUP_WINDOWS: usize = 20_000;
/// Upper bound on aligned read bases held at once when grouping contigs for the GPU.
const GPU_GROUP_MAX_WEIGHT: u64 = 1_000_000_000;

/// GPU variant of polishing a group of contigs: windows of all contigs in the group are
/// prepared on the CPU, eligible ones go to the GPU in one call, the rest (and any the GPU
/// fails on) are computed on the CPU exactly as without the GPU.
fn polish_group_gpu(
    group: &[&UnitigNode],
    final_graph: &UnitigGraph,
    twin_reads: &[TwinRead],
    args: &Cli,
    gpu: &GpuPoa,
) -> Vec<Option<(String, Vec<u8>)>> {
    let mut prepared: Vec<Option<(PoaConsensusBuilder, Vec<PreparedWindow>)>> = group
        .par_iter()
        .map(|contig| {
            let mut builder = fill_builder(contig, twin_reads, args)?;
            let windows = builder.prepare_windows();
            Some((builder, windows))
        })
        .collect();

    let mut eligible: Vec<(usize, usize)> = vec![];
    for (c, p) in prepared.iter().enumerate() {
        if let Some((_, windows)) = p {
            for (w, win) in windows.iter().enumerate() {
                if win.gpu_eligible {
                    eligible.push((c, w));
                }
            }
        }
    }
    let refs: Vec<&PreparedWindow> = eligible
        .iter()
        .map(|&(c, w)| &prepared[c].as_ref().unwrap().1[w])
        .collect();
    let gpu_start = std::time::Instant::now();
    let gpu_results = gpu.consensus(&refs);
    let n_ok = gpu_results.iter().filter(|r| r.is_some()).count();
    log::debug!(
        "GPU consensus for {} windows ({} ok, {} fall back to CPU) in {:?}",
        refs.len(),
        n_ok,
        refs.len() - n_ok,
        gpu_start.elapsed()
    );
    drop(refs);

    let mut per_contig: Vec<Vec<Option<Vec<u8>>>> = prepared
        .iter()
        .map(|p| p.as_ref().map_or(vec![], |(_, w)| vec![None; w.len()]))
        .collect();
    for ((c, w), res) in eligible.into_iter().zip(gpu_results.into_iter()) {
        per_contig[c][w] = res;
    }

    prepared
        .par_drain(..)
        .zip(per_contig.into_par_iter())
        .zip(group.par_iter())
        .map(|((p, gpu_cons), contig)| {
            let (builder, windows) = p?;
            let cons = builder.finish_windows(windows, gpu_cons);
            finalize_contig(contig, final_graph, cons, args)
        })
        .collect()
}

pub fn polish_assembly(final_graph: UnitigGraph, twin_reads: Vec<TwinRead>, args: &Cli) {
    let fasta_out_path = Path::new(args.output_dir.as_str()).join(POLISHED_CONTIGS_NAME);
    let mut fasta_writer = BufWriter::new(File::create(fasta_out_path).unwrap());
    let mut total_count = 0;
    let mut reset_count = 0;

    // Same order as before (BTreeMap order), so the output file is unchanged.
    let passing: Vec<&UnitigNode> = final_graph
        .nodes
        .iter()
        .filter(|(_, contig)| UnitigGraph::unitig_pass_filter(contig, args))
        .map(|(_, contig)| contig)
        .collect();
    let num_passing_nodes = passing.len();

    // Group consecutive contigs so that the total polishing weight of a group never
    // exceeds that of the heaviest single contig. Peak polishing memory therefore stays
    // at what the one-contig-at-a-time version needed, while groups of small contigs
    // are polished concurrently instead of one after another.
    let weights: Vec<u64> = passing.iter().map(|c| polishing_weight(c)).collect();
    let mut cap = weights.iter().copied().max().unwrap_or(0).max(1);

    let gpu = if args.gpu_polish {
        match GpuPoa::new() {
            Some(g) => {
                log::info!("GPU polishing enabled (cudapoa).");
                // The GPU needs thousands of windows per call to be efficient, so allow
                // larger contig groups (bounded by GPU_GROUP_MAX_WEIGHT aligned bases).
                cap = cap.max(GPU_GROUP_MAX_WEIGHT);
                Some(g)
            }
            None => {
                log::warn!("--gpu-polish requested but no GPU backend is available (build with --features gpu and check the CUDA device). Polishing on the CPU.");
                None
            }
        }
    } else {
        None
    };
    let window_counts: Vec<usize> = passing
        .iter()
        .map(|c| c.base_seq().len() / POLISH_WINDOW_STEP + 1)
        .collect();

    let mut start = 0;
    while start < passing.len() {
        let mut end = start;
        let mut group_weight = 0u64;
        let mut group_windows = 0usize;
        while end < passing.len()
            && (end == start
                || (group_weight + weights[end] <= cap
                    && (gpu.is_none() || group_windows < GPU_GROUP_WINDOWS)))
        {
            group_weight += weights[end];
            group_windows += window_counts[end];
            end += 1;
        }

        let results: Vec<Option<(String, Vec<u8>)>> = if let Some(gpu) = gpu.as_ref() {
            polish_group_gpu(&passing[start..end], &final_graph, &twin_reads, args, gpu)
        } else {
            passing[start..end]
                .par_iter()
                .map(|contig| polish_contig(contig, &final_graph, &twin_reads, args))
                .collect()
        };

        for (header, final_seq) in results.into_iter().flatten() {
            //Output user logging info at 10% intervals
            if reset_count == num_passing_nodes / 10 {
                log::info!(
                    "Polished {:.0}% of contigs...",
                    (total_count as f64 / num_passing_nodes as f64) * 100.0
                );
                reset_count = 0;
            }
            write!(&mut fasta_writer, ">{}\n", header).unwrap();
            fasta_writer.write_all(&final_seq).unwrap();
            fasta_writer.write_all(b"\n").unwrap();
            total_count += 1;
            reset_count += 1;
        }
        start = end;
    }
}

pub fn kmer_multiplicity(seq: &[u8]) -> f64 {
    if seq.len() < 1000 {
        return 0.;
    }

    let mut kmer_vec = vec![];
    fmh_seeds(seq, &mut kmer_vec, 15, 21);
    let mut kmer_multiplicity_map = FxHashMap::default();
    for kmer in kmer_vec.iter() {
        *kmer_multiplicity_map.entry(kmer).or_insert(0) += 1;
    }
    let mut sorted_multiplicities = kmer_multiplicity_map.values().collect::<Vec<_>>();
    sorted_multiplicities.sort();
    let robust_mean = sorted_multiplicities
        [sorted_multiplicities.len() / 10..sorted_multiplicities.len() * 9 / 10]
        .iter()
        .map(|x| *x)
        .sum::<usize>() as f64
        / (sorted_multiplicities.len() * 8 / 10) as f64;
    return robust_mean;
}

// fn _create_bam_header(sequences: Vec<(String, u32)>) -> Header {
//     // Create a new header
//     let mut header = Header::new();

//     // Add a HD (header) line indicating this is a BAM/SAM file
//     let mut hd = HeaderRecord::new(b"HD");
//     hd.push_tag(b"VN", &"1.6") // SAM/BAM specification version
//         .push_tag(b"SO", &"unknown"); // Sorting order
//     header.push_record(&hd);

//     // Add sequence information (SQ lines)
//     for (seq_name, length) in sequences {
//         let mut sq = HeaderRecord::new(b"SQ");
//         sq.push_tag(b"SN", &seq_name).push_tag(b"LN", &length); // Sequence length
//         header.push_record(&sq);
//     }

//     header
// }
