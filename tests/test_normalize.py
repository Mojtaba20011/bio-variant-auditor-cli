"""Tests for Tan et al. (2015) allele normalization and multi-allelic splitting."""

from __future__ import annotations

from pathlib import Path

from bio_variant_auditor.normalize import (
    ReferenceFASTA,
    normalize_allele,
    normalize_vcf_file,
)


def test_right_and_left_trim_without_fasta():
    na = normalize_allele("chr17", 105, "GCT", "GAT")
    assert na.pos == 106
    assert na.ref == "C"
    assert na.alt == "A"
    assert na.right_trimmed is True
    assert na.left_trimmed is True
    assert na.left_aligned_fasta is False


def test_deletion_trailing_padding_trimmed():
    na = normalize_allele("chr17", 100, "ATCG", "AG")
    assert na.pos == 100
    assert na.ref == "ATC"
    assert na.alt == "A"
    assert na.right_trimmed is True


def test_symbolic_allele_unchanged():
    na = normalize_allele("chr17", 500, "A", "<DEL>")
    assert (na.pos, na.ref, na.alt) == (500, "A", "<DEL>")


def test_fasta_left_alignment_inside_homopolymer(demo_fasta: Path):
    # >chr17 sequence: ACGTACGTACAAAAACGT...
    # Positions 1-based: 1..10 = ACGTACGTAC, 11..15 = AAAAA, 16 = C
    ref = ReferenceFASTA.from_fasta(demo_fasta)
    # Deleting 'A' at pos 15 (ref=AA at 14-15 -> A) should left-align to pos 10 (CA -> C)
    na = normalize_allele("chr17", 14, "AA", "A", ref_fasta=ref)
    assert na.pos == 10
    assert na.ref == "CA"
    assert na.alt == "C"
    assert na.left_aligned_fasta is True


def test_normalize_vcf_splits_multiallelic_and_remaps_fields(write_vcf, tmp_path: Path):
    p = write_vcf(
        "multi.vcf",
        [
            "chr17\t210\trs1\tGCT\tGAT,GTT\t99\tPASS\tDP=120;AF=0.30,0.25;AC=1,2\tGT:DP:AD:ADF:ADR\t1/2:120:54,36,30:27,18,15:27,18,15",
        ],
    )
    out = tmp_path / "norm.vcf"
    stats = normalize_vcf_file(p, out, split_multiallelic=True)

    assert stats.input_records == 1
    assert stats.output_records == 2
    assert stats.multiallelic_sites_split == 1
    assert stats.normalization_mode == "trimmed_only"
    assert stats.sha256_input != stats.sha256_output

    lines = [ln for ln in out.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    assert len(lines) == 2
    assert lines[0].split("\t")[1:5] == ["211", "rs1", "C", "A"]
    assert "AF=0.30" in lines[0]
    assert "AC=1" in lines[0]
    assert "1/.:120:54,36:27,18:27,18" in lines[0]
    assert lines[1].split("\t")[1:5] == ["211", "rs1", "C", "T"]
    assert "AF=0.25" in lines[1]
    assert "AC=2" in lines[1]
    assert "./1:120:54,30:27,15:27,15" in lines[1]


def test_normalize_idempotent(write_vcf, tmp_path: Path):
    p = write_vcf(
        "raw.vcf",
        ["chr17\t105\trs1\tGCT\tGAT\t99\tPASS\tDP=50\tGT:DP\t0/1:50"],
    )
    out1 = tmp_path / "n1.vcf"
    out2 = tmp_path / "n2.vcf"
    normalize_vcf_file(p, out1)
    s2 = normalize_vcf_file(out1, out2)
    assert s2.alleles_right_trimmed == 0
    assert s2.alleles_left_trimmed == 0
    assert s2.alleles_unchanged == 1


def test_normalize_multisample_and_number_g_diploid(write_vcf, tmp_path: Path):
    hdr = (
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">\n'
        '##FORMAT=<ID=GL,Number=G,Type=Float,Description="GL">\n'
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="GP">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    )
    # 2 ALTs (3 alleles total): diploid PL ordering = (0,0),(0,1),(1,1),(0,2),(1,2),(2,2)
    p = write_vcf(
        "ms_pl.vcf",
        [
            "chr17\t210\trs1\tGCT\tGAT,GTT\t99\tPASS\tAF=0.3,0.2\tGT:AD:PL:GL:GP\t"
            "0/1:50,30,20:100,0,120,90,140,200:-10,0,-12,-9,-14,-20:0.1,0.8,0.05,0.03,0.01,0.01\t"
            "1/2:20,40,40:180,90,60,80,0,70:-18,-9,-6,-8,0,-7:0.0,0.05,0.1,0.05,0.7,0.1"
        ],
        header=hdr,
    )
    out = tmp_path / "ms_norm.vcf"
    stats = normalize_vcf_file(p, out, split_multiallelic=True)
    assert stats.samples_processed == 2
    assert stats.output_records == 2
    assert stats.number_g_fields_remapped == 12  # 3 fields x 2 samples x 2 split records
    assert stats.unremappable_fields_cleared == 0

    lines = [ln for ln in out.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    assert len(lines) == 2
    cols0 = lines[0].split("\t")
    cols1 = lines[1].split("\t")
    assert len(cols0) == 11  # matches 2 samples in header
    assert len(cols1) == 11
    # ALT 1 (k=1): indices (0,1,2)
    assert cols0[9] == "0/1:50,30:100,0,120:-10,0,-12:0.1,0.8,0.05"
    assert cols0[10] == "1/.:20,40:180,90,60:-18,-9,-6:0.0,0.05,0.1"
    # ALT 2 (k=2): indices (0,3,5)
    assert cols1[9] == "0/.:50,20:100,90,200:-10,-9,-20:0.1,0.03,0.01"
    assert cols1[10] == "./1:20,40:180,80,70:-18,-8,-7:0.0,0.05,0.1"


def test_normalize_number_g_3alt_and_haploid_and_malformed(write_vcf, tmp_path: Path):
    hdr = (
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    )
    # 3 ALTs (n_alleles=4): diploid=10 entries, haploid=4 entries, malformed=5 entries
    p = write_vcf(
        "g_cases.vcf",
        [
            "chr17\t100\tr3\tA\tC,G,T\t99\tPASS\t.\tGT:PL\t0/3:0,1,2,3,4,5,6,7,8,9",
            "chr17\t200\trh\tA\tC,G,T\t99\tPASS\t.\tGT:PL\t2:10,20,30,40",
            "chr17\t300\trbad\tA\tC,G\t99\tPASS\t.\tGT:PL\t0/1:1,2,3,4,5",
        ],
        header=hdr,
    )
    out = tmp_path / "g_out.vcf"
    stats = normalize_vcf_file(p, out, split_multiallelic=True)
    assert stats.unremappable_fields_cleared == 2
    assert any("unsupported ploidy" in w for w in stats.warnings)
    lines = [ln for ln in out.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    # Record 1 split into 3: (0,1,2), (0,3,5), (0,6,9)
    assert lines[0].endswith("0/.:0,1,2")
    assert lines[1].endswith("0/.:0,3,5")
    assert lines[2].endswith("0/1:0,6,9")
    # Record 2 haploid (GT=2) split into 3: (10,20), (10,30), (10,40)
    assert lines[3].endswith(".:10,20")
    assert lines[4].endswith("1:10,30")
    assert lines[5].endswith(".:10,40")
    # Record 3 malformed cleared to '.'
    assert lines[6].endswith("0/1:.")
    assert lines[7].endswith("0/.:.")


def test_normalize_fai_indexed_fasta_and_ref_mismatch_policies(write_vcf, tmp_path: Path, demo_fasta: Path):
    import pytest

    # Verify auto-indexed disk access (no sequence loaded into memory)
    with ReferenceFASTA.from_fasta(demo_fasta) as ref:
        assert ref.access_mode == "fai_indexed"
        assert ref.sequence_slice_1based("chr17", 1, 10) == "ACGTACGTAC"
        assert ref.base_at_1based("chr17", 15) == "A"

    # Explicit .fai file matching LF or CRLF
    raw_fa = demo_fasta.read_bytes()
    hdr_end = raw_fa.index(b"\n") + 1
    seq_line = raw_fa[hdr_end:]
    fai_p = tmp_path / "mini.fa"
    fai_p.write_bytes(raw_fa)
    stripped_len = len(seq_line.rstrip(b"\r\n"))
    Path(f"{fai_p}.fai").write_text(f"chr17\t{stripped_len}\t{hdr_end}\t{stripped_len}\t{len(seq_line)}\n", encoding="utf-8")
    with ReferenceFASTA.from_fasta(fai_p) as ref_fai:
        assert ref_fai.access_mode == "fai_indexed"
        assert ref_fai.sequence_slice_1based("chr17", 11, 5) == "AAAAA"

    # REF mismatch: base 1..4 is ACGT, pass wrong REF='TTTT'
    bad_vcf = write_vcf("mismatch.vcf", ["chr17\t1\t.\tTTTT\tT\t99\tPASS\t.\tGT\t0/1"])
    out = tmp_path / "m_out.vcf"
    with pytest.raises(ValueError, match="REF mismatch"):
        normalize_vcf_file(bad_vcf, out, fasta_path=demo_fasta, ref_mismatch_policy="error")

    s_skip = normalize_vcf_file(bad_vcf, out, fasta_path=demo_fasta, ref_mismatch_policy="skip")
    assert s_skip.ref_mismatch_records == 1
    assert s_skip.output_records == 0

    s_warn = normalize_vcf_file(bad_vcf, out, fasta_path=demo_fasta, ref_mismatch_policy="warn")
    assert s_warn.ref_mismatch_records == 1
    assert s_warn.output_records == 1
    assert any("Fallback to trimmed_only" in w for w in s_warn.warnings)


def test_normalize_spanning_deletion_and_multisample_mismatch(write_vcf, tmp_path: Path):
    import pytest

    na = normalize_allele("chr17", 100, "A", "*")
    assert (na.pos, na.ref, na.alt) == (100, "A", "*")

    hdr = (
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    )
    bad_ms = write_vcf("bad_ms.vcf", ["chr17\t100\t.\tA\tG\t99\tPASS\t.\tGT\t0/1"], header=hdr)
    with pytest.raises(ValueError, match="Sample column count mismatch"):
        normalize_vcf_file(bad_ms, tmp_path / "out.vcf")

