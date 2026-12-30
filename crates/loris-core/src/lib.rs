//! Loris core library: single-pass zero-BAM genomic profiling directly from bulk RNA-seq FASTQs
//! on top of Langur `.lidx v2` splice graphs and `.lann v1` companion annotation databases.

#![forbid(unsafe_code)]

pub mod align_filter;
pub mod ase;
pub mod cis_splice;
pub mod cnv;
pub mod compare;
pub mod error;
pub mod fingerprint;
pub mod fusion;
pub mod indel;
pub mod index_preset;
pub mod io;
pub mod joint;
pub mod lann;
pub mod microbial;
pub mod orf;
pub mod pileup;
pub mod posthoc_compare;
pub mod rescue;
pub mod sim;
pub mod variants;
pub mod vector_cassettes;
pub mod xeno;

pub use error::{LorisError, Result};
