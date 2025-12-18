use rust_htslib::bam::Read;
use rust_htslib::bam::{self, FetchDefinition};

use std::{collections::HashSet, path::PathBuf};
use thiserror::Error;

// Error types
#[non_exhaustive]
#[derive(Error, Debug)]
pub enum UnmapError {
    #[error("Failed to find file {0}")]
    FailedToFindFile(PathBuf),

    #[error("Failed to fetch {0} from bam file {1}")]
    FailedToFetch(String, PathBuf),

    #[error("Failed to open BAM file")]
    BamOpen(#[from] rust_htslib::errors::Error),
}

// Counts of different types of reads to umap
#[derive(Debug)]
pub struct UnmappedCounts {
    read_unmapped: u32,
    mate_unmapped: u32,
    both_unmapped: u32,
    split_against_microbial_contig: u32,
}

/// Convert contig names to TIDs
fn contigs_to_tid(
    refnames: &HashSet<String>,
    bam: &rust_htslib::bam::IndexedReader,
) -> HashSet<u32> {
    let tids: HashSet<u32> = refnames
        .iter()
        .map(|s| bam.header().tid(s.as_bytes()))
        .filter_map(|x| x)
        .collect();
    tids
}

/// Count different classes of unmapped reads in a BAM file (slow, record-by-record).
///
/// This function iterates over **all alignment records** in a BAM file using
/// `rust_htslib` and classifies each primary, non-supplementary alignment into
/// broad unmapped categories based on SAM flag fields.
///
/// ### Classification rules
/// For each record:
/// * **Supplementary alignments** (`0x800`) are ignored.
/// * **Secondary alignments** (`0x100`) are ignored.
/// * Reads are classified using `is_unmapped()` and `is_mate_unmapped()`:
///   * `both_unmapped`: read and/or mate unmapped  
///   * `read_unmapped`: read unmapped, mate mapped  
///   * `mate_unmapped`: read mapped, mate unmapped
///
/// ⚠️ **Important:** as currently implemented, `both_unmapped` may be
/// **double-counted** for paired-end reads because each read is processed
/// independently.
///
/// ### Performance
/// This implementation performs a full scan over all BAM records and does not
/// use index-based region queries. It is therefore **O(N)** in the number of
/// records and may be slow for large BAM files. A faster index-based variant is
/// intended for future use.
///
/// ### Arguments
/// * `bamfile` – Path to an indexed BAM file (`.bam` with corresponding `.bai`).
/// * `microbial_contigs` – Set of contig names representing microbial references.
///   Currently unused, but reserved for future handling of split/supplementary
///   alignments against microbial decoy contigs.
///
/// ### Errors
/// Returns [`UnmapError`] if:
/// * the BAM file cannot be opened or read
/// * the BAM index is missing or invalid
///
/// ### Returns
/// A [`UnmappedCounts`] struct containing counts of unmapped read categories.
///
/// ### Examples
/// ```no_run
/// use std::collections::HashSet;
/// use std::path::PathBuf;
///
/// let bam = PathBuf::from("sample.bam");
/// let microbial = HashSet::new();
///
/// let counts = count_unmapped_types_slow(&bam, &microbial)?;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
// pub fn count_unmapped_types_slow(
//     bamfile: &PathBuf,
//     microbial_contigs: Option<&HashSet<String>>,
// ) -> Result<UnmappedCounts, UnmapError> {
// TODO: return thiserror

// // Create reader to bam
// let mut bam = rust_htslib::bam::Reader::from_path(bamfile)?;

// // Convert Text microbial contigs to tids
// // let tids: HashSet<i32> = match microbial_contigs {
// //     None => HashSet::new(),
// //     Some(contignames) => contigs_to_tid(contignames, &bam),
// // };

// // Pull header info (for mapping tid to reference seq name)
// let header = bam.header();
// header.target_names();

// // Recursive count
// let mut read_unmapped: u32 = 0;
// let mut mate_unmapped: u32 = 0;
// let mut both_unmapped: u32 = 0;
// let mut split_against_microbial_contig: u32 = 0;

// for r in bam.records() {
//     let record = r.expect("failed to read record");
//     // Ignore supplementary alignments (chimeric / split reads) unless they map to a microbial_contig
//     if record.is_supplementary() {
//         //TODO: Check whether contig is in list of microbial decoy contigs
//         if tids.contains(record.tid() as u32) {
//             split_against_microbial_contig += 1;
//         }
//         continue;
//     }

//     // Ignore multi-mapped reads
//     if record.is_secondary() {
//         continue;
//     }

//     // As implemented these counts will double count both_unmapped since it will see record twice

//     // Both read & mate unmapped
//     if record.is_unmapped() & record.is_mate_unmapped() {
//         both_unmapped += 1;
//         continue;
//     }

//     // Read but not mate unmapped
//     if record.is_unmapped() & !record.is_mate_unmapped() {
//         read_unmapped += 1;
//         continue;
//     }

//     // Just mate unmapped
//     if !record.is_unmapped() & record.is_mate_unmapped() {
//         mate_unmapped += 1
//     }
// }

// // Return counts
// Ok(UnmappedCounts {
//     read_unmapped,
//     mate_unmapped,
//     both_unmapped,
//     split_against_microbial_contig,
// })
// }

pub fn fetch_unmapped_reads(
    bamfile: &PathBuf,
    microbial_contigs: Option<&HashSet<String>>,
) -> Result<UnmappedCounts, UnmapError> {
    // Create One Indexed Bam Reader for each fetch operation
    let mut bam = bam::IndexedReader::from_path(bamfile)?;

    // Create decoy contig set as a set of TIDs
    let decoy_contigs: HashSet<String> = match microbial_contigs {
        None => HashSet::new(),
        Some(set) => set.clone(),
    };
    let decoy_tids = contigs_to_tid(&decoy_contigs, &bamreader);

    // FETCH UNMAPPED READS
    // Create a new bam reader specifically for unmapped
    let mut bam_unmapped = bam::IndexedReader::from_path(bamfile)?;

    // Fetch Reads with the Unmapped flag
    bam_unmapped
        .fetch(FetchDefinition::Unmapped)
        .map_err(|_err| UnmapError::FailedToFetch("Unmapped reads".to_string(), bamfile.clone()))?;

    // Iterate through, excl
    for result in bam_unmapped.rc_records() {}
    // // Fetch all read names mapped to decoy and write to file
    // bamreader.fetch(decoy_tids);
    Ok(UnmappedCounts {
        read_unmapped: todo!(),
        mate_unmapped: todo!(),
        both_unmapped: todo!(),
        split_against_microbial_contig: todo!(),
    })
}
