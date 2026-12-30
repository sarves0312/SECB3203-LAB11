"""Week 12 - Biopython for records, translation, alignment, ORFs and FASTQ filtering."""
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction


def read_records(path, fmt: str = "fasta") -> list:
    """Read all records of a file in the given format (fasta, fastq, genbank...)."""
    fmt_clean = fmt.strip().lower()
    if fmt_clean not in {"fasta", "fastq", "genbank"}:
        raise ValueError(f"Unsupported sequence format: {fmt!r}")
    return list(SeqIO.parse(path, fmt_clean))


def translate_record(record, to_stop: bool = True) -> str:
    """Translate a record; trailing bases that do not fill a codon are ignored."""
    seq = record.seq
    trimmed = seq[: (len(seq) // 3) * 3]
    return str(trimmed.translate(to_stop=to_stop))


def gc_table(records) -> list[dict]:
    """One row per record with id, length and GC percentage (2 decimals)."""
    rows: list[dict] = []
    for rec in records:
        length = len(rec.seq)
        gc_pct = round(float(gc_fraction(rec.seq)) * 100.0, 2) if length > 0 else 0.0
        rows.append(
            {
                "id": rec.id,
                "length": length,
                "gc_percent": gc_pct,
            }
        )
    return rows


def pairwise_score(a: str, b: str, mode: str = "global") -> float:
    """Alignment score with match +2, mismatch -1, gap open -2, gap extend -0.5."""
    mode_clean = mode.strip().lower()
    if mode_clean not in {"global", "local"}:
        raise ValueError(f"Unsupported alignment mode: {mode!r}")

    aligner = PairwiseAligner()
    aligner.mode = mode_clean
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -2.0
    aligner.extend_gap_score = -0.5
    return float(aligner.score(a.upper(), b.upper()))


def _find_orfs_on_strand(seq_str: str, strand: int, min_aa: int) -> list[tuple[int, int, str]]:
    """Find ORFs on one strand (+1 forward or -1 reverse-complemented)."""
    hits: list[tuple[int, int, str]] = []
    n_bases = len(seq_str)

    for frame in range(3):
        usable_len = ((n_bases - frame) // 3) * 3
        if usable_len < 3:
            continue
        frame_seq = Seq(seq_str[frame : frame + usable_len])
        protein = str(frame_seq.translate(to_stop=False))

        aa_offset = 0
        # Drop the last segment because it has no trailing stop codon.
        segments = protein.split("*")[:-1]
        for seg in segments:
            m_idx = seg.find("M")
            if m_idx != -1:
                orf_aa = seg[m_idx:]
                if len(orf_aa) >= min_aa:
                    start_nt = frame + 3 * (aa_offset + m_idx)
                    hits.append((start_nt, strand, orf_aa))
            aa_offset += len(seg) + 1  # +1 accounts for the '*' stop codon

    return hits


def find_orfs(seq: str, min_aa: int = 30) -> list[tuple[int, int, str]]:
    """Find ATG...stop open reading frames on both strands.

    Returns (start, strand, protein) tuples sorted by strand then start. start
    is the 0-based nucleotide index on that strand (the reverse complement for
    strand -1). Only ORFs that end in a stop codon and have at least min_aa
    amino acids are reported.
    """
    seq_upper = seq.upper()
    rev_comp = str(Seq(seq_upper).reverse_complement())

    orfs = _find_orfs_on_strand(seq_upper, 1, min_aa)
    orfs.extend(_find_orfs_on_strand(rev_comp, -1, min_aa))

    # +1 strand first, then -1, then ascending start index.
    orfs.sort(key=lambda item: (-item[1], item[0]))
    return orfs


def filter_fastq(in_path, out_path, min_mean_q: float = 20.0) -> int:
    """Keep reads whose mean Phred quality is at least min_mean_q; return how many."""
    records = list(SeqIO.parse(in_path, "fastq"))
    kept = []
    for rec in records:
        quals = rec.letter_annotations.get("phred_quality", [])
        mean_q = (sum(quals) / len(quals)) if quals else 0.0
        if mean_q >= min_mean_q:
            kept.append(rec)

    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(kept, out_file, "fastq")
    return len(kept)