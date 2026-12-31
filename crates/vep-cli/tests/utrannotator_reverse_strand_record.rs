// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! `--plugin UTRAnnotator` through the `vep` binary on a record whose alleles
//! are given on the reverse strand: an Ensembl-format or region record on
//! strand -1, and an HGVS notation on a reverse-strand transcript. The record
//! carries the two fields of its forward-strand twin. Ensembl VEP's plugin
//! reads the allele as the record writes it (UTRAnnotator.pm:153) and turns it
//! by the transcript's strand alone (UTRAnnotator.pm:208, 1167-1177), so it
//! splices the complement of the changed base into the 5' UTR.

use std::path::Path;

mod common;

const GAINED_STOP: &str = "5_prime_UTR_uORF_stop_codon_gain_variant";

/// The `5UTR_consequence` and `5UTR_annotation` of each record's row on the
/// reverse-strand ENST00000619120, in input order.
fn annotate(format: &str, records: &[&str]) -> Vec<(String, String)> {
    let corpus = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/golden/116/GRCh38-plugin-utr-annotator");
    let tmp = tempfile::tempdir().unwrap();
    let input = tmp.path().join("in.txt");
    std::fs::write(&input, records.join("\n") + "\n").unwrap();
    let output = tmp.path().join("out.txt");
    let run = common::isolated_vep_anywhere()
        .arg("-i")
        .arg(&input)
        .arg("-o")
        .arg(&output)
        .args(["--format", format, "--offline", "--json_cache"])
        .arg(corpus.join("json_cache"))
        .arg("--fasta")
        .arg(corpus.join("reference.fa.gz"))
        .args(["--species", "homo_sapiens", "--assembly", "GRCh38"])
        .args(["--force_overwrite", "--no_stats", "--quiet"])
        .args(["--tab", "--fields"])
        .arg("Feature,5UTR_consequence,5UTR_annotation")
        .arg("--plugin")
        .arg(format!(
            "UTRAnnotator,file={}",
            corpus
                .join("data/uORF_5UTR_GRCh38_PUBLIC.chr21.txt")
                .display()
        ))
        .output()
        .expect("vep binary runs");
    assert_eq!(
        run.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    std::fs::read_to_string(&output)
        .unwrap()
        .lines()
        .filter_map(|line| line.strip_prefix("ENST00000619120\t"))
        .map(|fields| {
            let (consequence, annotation) = fields.split_once('\t').unwrap();
            (consequence.to_owned(), annotation.to_owned())
        })
        .collect()
}

/// `G>T` at 21:14546344 turns an upstream ORF's `TGC` into the stop codon
/// `TGA`; `G>T` at 21:14546209 turns a `CAA` into `AAA`, no stop codon, where
/// the complement of the changed base would make `TAA`.
#[test]
fn a_reverse_strand_record_writes_the_rows_of_its_forward_strand_twin() {
    let expected = [
        (
            GAINED_STOP.to_owned(),
            "Evidence=True:KozakContext=CTGATGC:KozakStrength=Weak:newSTOPDistanceToCDS=416:ref_StartDistanceToCDS=422:ref_type=uORF".to_owned(),
        ),
        ("-".to_owned(), "-".to_owned()),
    ];
    for (format, records) in [
        (
            "ensembl",
            [
                "21\t14546344\t14546344\tG/T\t+",
                "21\t14546209\t14546209\tG/T\t+",
            ],
        ),
        (
            "ensembl",
            [
                "21\t14546344\t14546344\tC/A\t-",
                "21\t14546209\t14546209\tC/A\t-",
            ],
        ),
        (
            "region",
            ["21:14546344-14546344:-1/A", "21:14546209-14546209:-1/A"],
        ),
        (
            "hgvs",
            ["ENST00000619120.5:c.-414C>A", "ENST00000619120.5:c.-279C>A"],
        ),
    ] {
        assert_eq!(annotate(format, &records), expected, "{format} {records:?}");
    }
}
