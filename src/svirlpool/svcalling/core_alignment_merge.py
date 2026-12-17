"""Cross-sample merge of SVcomposites by aligning the consensus cores.

On by default (``svirlpool sv-calling --core-alignment-merge``);
``--no-core-alignment-merge`` leaves the INS/DEL merge to the pairwise rule.

Idea: every SVpattern sits on a consensus sequence (``consensusID``,
``read_start``/``read_end`` on the padded consensus). Two consensuses whose
reference placements overlap (different samples, or two haplotypes of one
sample) are aligned with minimap2 (mappy, in-process), core against core. An SV ``x`` on consensus
A is *present* on consensus B when the A-B alignment across ``x`` and its flanks
is near-identical (few indel bases); its interval then projects through the
alignment onto B. ``x`` and an SV ``y`` of B are the same allele when one of
them is present on the other's consensus and its projection overlaps the other.
This judges "same allele" by sequence, so

- tandem-repeat length variants are compared by the length difference of the
  haplotypes, not by the sizes of the reference-alignment indels;
- one haplotype decomposed differently (INS 149 + 199 + 597 vs INS 944) links
  every piece to the single event;
- two different events near each other (or sharing a repeatID) are not linked
  unless the haplotypes say so.

Pairs that the alignment cannot judge (an SV without aligned flanks, cores that
do not align) fall back to the existing pairwise rule. See
``82621f3:experiments/core_ava_merge/DESIGN.md``.
"""

from __future__ import annotations

import logging
import pickle
import sqlite3
import time
from bisect import bisect_right
from collections import Counter, defaultdict
from collections.abc import Callable
from itertools import combinations
from pathlib import Path

import attrs
import mappy

from ..localassembly import SVpatterns
from ..util.datastructures import UnionFind
from .SVcomposite import SVcomposite

log = logging.getLogger(__name__)

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


@attrs.define(frozen=True)
class CoreAlnParams:
    #: bases of flank on each side of an SV that must agree between the two
    #: haplotypes (clipped to the aligned part of the two cores)
    flank: int = 150
    #: at least this many aligned bases on each side of the SV, else this side
    #: of the pair cannot be judged
    min_flank: int = 30
    #: tolerance for indel bases between the two haplotypes inside the window:
    #: max(abs_tol, frac_tol * SV size)
    abs_tol: int = 10
    frac_tol: float = 0.1
    #: an inserted sequence may differ by at most this fraction of mismatches
    max_mismatch_frac: float = 0.2
    #: slack around the projected interval when looking for the partner SV
    link_slack: int = 50
    #: insertions/deletions of the alignment closer than this count by their
    #: net length (0: every indel base counts)
    cancel_dist: int = 50
    preset: str = "asm20"
    #: only this many bases on each side of the placement ranges of a core's SVs
    #: (in the group) are aligned; the decisions look at the SVs and their
    #: flanks, and long repetitive cores cost minutes otherwise (None: whole cores)
    crop_margin: int | None = 5000
    #: groups with more (cropped) core bases than this are not aligned (their
    #: pairs fall back to the pairwise rule); bounds the work of one group
    max_group_bp: int = 300_000
    #: band around the diagonal implied by the reference placements of two cores
    #: (plus the indel bases of their SVs) in which alignment blocks are kept
    diagonal_band: int = 1000
    #: link "twins": one haplotype difference placed differently by the two
    #: consensus-to-reference alignments (see merge_same_type_with_core_alignments)
    link_twins: bool = True


@attrs.define
class CoreAlignmentMerge:
    """Everything --core-alignment-merge needs, handed to the vertical merge."""

    #: {(samplename, consensusID): (core start on the padded consensus, core)}
    cores: dict[tuple[str, str], tuple[int, str]]
    params: CoreAlnParams = attrs.field(factory=CoreAlnParams)
    #: when set, every judged composite pair is written to <dir>/pairs.<chr>.jsonl
    pair_log_dir: str | None = None


# --------------------------------------------------------------------------- #
# core sequences from the per-sample DBs
# --------------------------------------------------------------------------- #


def parse_core_description(description: str) -> tuple[int, int] | None:
    """core=S-E from a consensus description (positions on the padded consensus),
    None if the description has none (DBs written before c6ac4b4)."""
    for token in description.split():
        if token.startswith("core="):
            s, e = token[5:].split("-")
            return int(s), int(e)
    return None


def _load_cores_job(args) -> tuple[str, dict[str, tuple[int, str]], int, float]:
    samplename, db_path, consensusIDs = args
    t0 = time.perf_counter()
    cores, without_core = load_core_sequences(db_path, consensusIDs)
    return samplename, cores, without_core, time.perf_counter() - t0


def load_cores_for_composites(
    composites: list[SVcomposite],
    db_paths: list[Path | str],
    samplenames: list[str],
    threads: int = 1,
) -> dict[tuple[str, str], tuple[int, str]]:
    """Cores of every consensus that carries an INS or DEL composite, all samples."""
    from concurrent.futures import ProcessPoolExecutor

    wanted: dict[str, set[str]] = defaultdict(set)
    for svc in composites:
        if issubclass(
            svc.sv_type, (SVpatterns.SVpatternInsertion, SVpatterns.SVpatternDeletion)
        ):
            for p in svc.svPatterns:
                wanted[p.samplename].add(p.consensusID)
    jobs = [
        (s, db, wanted.get(s, set()))
        for s, db in zip(samplenames, db_paths, strict=True)
    ]
    out: dict[tuple[str, str], tuple[int, str]] = {}
    with ProcessPoolExecutor(max_workers=max(1, min(threads, len(jobs)))) as ex:
        for samplename, cores, without_core, seconds in ex.map(_load_cores_job, jobs):
            log.info(
                "CORE_ALN_MERGE|CORES|sample=%s|n=%d|bp=%d|seconds=%.1f",
                samplename,
                len(cores),
                sum(len(s) for _, s in cores.values()),
                seconds,
            )
            if without_core:
                log.warning(
                    "--core-alignment-merge: %d consensus sequences of %s have no "
                    "core= in their description (a DB written before the consensus "
                    "headers named the core); their SVs are merged by the pairwise "
                    "rule",
                    without_core,
                    samplename,
                )
            for cid, value in cores.items():
                out[(samplename, cid)] = value
    return out


def load_core_sequences(
    db_path: Path | str, consensusIDs: set[str] | None = None
) -> tuple[dict[str, tuple[int, str]], int]:
    """({consensusID: (core_start on the padded consensus, core sequence)},
    number of wanted consensuses without a core description).

    Streams the consensus_sequences table (the padded sequences are ~75 kb each,
    ~5 Gb per 30x sample) and keeps only the cores of the wanted consensuses.
    """
    out: dict[str, tuple[int, str]] = {}
    without_core = 0
    uri = f"file:{db_path}?mode=ro"
    conn = sqlite3.connect(uri, uri=True, timeout=60)
    try:
        cur = conn.execute(
            "SELECT consensusID, sequence, description FROM consensus_sequences"
        )
        for consensusID, blob, description in cur:
            if consensusIDs is not None and consensusID not in consensusIDs:
                continue
            core = parse_core_description(description or "")
            if core is None:
                without_core += 1
                continue
            s, e = core
            padded: str = pickle.loads(blob)
            out[consensusID] = (s, padded[s:e].upper())
    finally:
        conn.close()
    return out, without_core


# --------------------------------------------------------------------------- #
# where a composite sits on its consensus core
# --------------------------------------------------------------------------- #


@attrs.define
class CoreSV:
    """A composite's interval on its consensus core, reference-forward oriented.

    [start, end) is where the event sits (the inserted bases of an insertion, a
    point for a deletion); [amb_start, amb_end) extends it over the bases across
    which the same event could be placed (an indel inside a tandem repeat can
    shift by whole periods without changing the haplotype).
    """

    key: tuple[str, str]  # (samplename, consensusID)
    start: int
    end: int
    size: int
    amb_start: int = -1
    amb_end: int = -1
    #: the composite's reference interval (chr dropped; one chromosome per group)
    ref_start: int = -1
    ref_end: int = -1

    def __attrs_post_init__(self):
        if self.amb_start < 0:
            self.amb_start = self.start
        if self.amb_end < 0:
            self.amb_end = self.end


#: cap of the placement-ambiguity extension on each side (bp)
MAX_SHIFT: int = 1000


def insertion_shift_range(
    seq: str, s: int, e: int, cap: int = MAX_SHIFT
) -> tuple[int, int]:
    """[s - L, e + R]: how far the inserted bases seq[s:e] can slide in seq."""
    n = len(seq)
    r = 0
    while r < cap and e + r < n and seq[s + r] == seq[e + r]:
        r += 1
    left = 0
    while left < cap and s - 1 - left >= 0 and seq[s - 1 - left] == seq[e - 1 - left]:
        left += 1
    return s - left, e + r


def deletion_shift_range(
    seq: str, s: int, deleted: str, cap: int = MAX_SHIFT
) -> tuple[int, int]:
    """[s - L, s + R]: how far a deletion of `deleted` at point s can slide in seq."""
    m = len(deleted)
    if m == 0:
        return s, s
    n = len(seq)
    r = 0
    while r < cap and s + r < n and seq[s + r] == deleted[r % m]:
        r += 1
    left = 0
    while (
        left < cap
        and s - 1 - left >= 0
        and seq[s - 1 - left] == deleted[m - 1 - (left % m)]
    ):
        left += 1
    return s - left, s + r


def composite_consensus_key(svc: SVcomposite) -> tuple[str, str] | None:
    """(samplename, consensusID) if all patterns come from one consensus, else None."""
    keys = {(p.samplename, p.consensusID) for p in svc.svPatterns}
    return next(iter(keys)) if len(keys) == 1 else None


def composite_strand(svc: SVcomposite) -> bool | None:
    """aln_is_reverse shared by all primitives of the composite, else None."""
    strands = {prim.aln_is_reverse for p in svc.svPatterns for prim in p.SVprimitives}
    return next(iter(strands)) if len(strands) == 1 else None


def core_interval_of_composite(
    svc: SVcomposite, core_start: int, oriented_core: str, reverse: bool
) -> CoreSV | None:
    """The composite's interval on its core, oriented to the reference strand.

    read_start/read_end of the primitives are forward positions on the padded
    consensus; ``reverse`` says whether the core was reverse complemented to
    match the reference strand (the consensus aligns in reverse).
    """
    key = composite_consensus_key(svc)
    if key is None or composite_strand(svc) is not reverse:
        return None
    core_len = len(oriented_core)
    s = min(p.read_start for p in svc.svPatterns) - core_start
    e = max(p.read_end for p in svc.svPatterns) - core_start
    if s > e:
        s, e = e, s
    if s < 0 or e > core_len:
        return None
    if reverse:
        s, e = core_len - e, core_len - s
    amb_s, amb_e = s, e
    if len(svc.svPatterns) == 1:
        pattern = svc.svPatterns[0]
        if isinstance(pattern, SVpatterns.SVpatternInsertion) and e > s:
            amb_s, amb_e = insertion_shift_range(oriented_core, s, e)
        elif isinstance(pattern, SVpatterns.SVpatternDeletion) and e - s <= 1:
            deleted = pattern.get_sequence()
            if deleted:
                amb_s, amb_e = deletion_shift_range(oriented_core, s, deleted.upper())
                amb_e = max(amb_e, e)
    return CoreSV(
        key=key,
        start=s,
        end=e,
        size=abs(svc.get_size()),
        amb_start=amb_s,
        amb_end=amb_e,
        ref_start=svc.ref_start[1],
        ref_end=svc.ref_end[1],
    )


# --------------------------------------------------------------------------- #
# minimap2 (mappy) alignments of cores
# --------------------------------------------------------------------------- #


@attrs.define
class Block:
    """One minimap2 alignment block, + strand, with its CIGAR (=/X/I/D)."""

    qs: int
    qe: int
    ts: int
    te: int
    score: int
    cigar: list[tuple[int, str]]


def parse_cigar(cg: str) -> list[tuple[int, str]]:
    out: list[tuple[int, str]] = []
    n = 0
    for ch in cg:
        if ch.isdigit():
            n = n * 10 + ord(ch) - 48
        else:
            out.append((n, ch))
            n = 0
    return out


#: asm20 scoring (minimap2 -A1 -B4 -O6,26 -E2,1); mappy does not report the
#: DP score, so blocks are scored from their difference string
_MATCH, _MISMATCH, _GAP_OPEN, _GAP_EXT, _GAP_OPEN2, _GAP_EXT2 = 1, 4, 6, 2, 26, 1


def cigar_and_score_from_cs(cs: str) -> tuple[list[tuple[int, str]], int]:
    """=/X/I/D operations and the asm20 alignment score of a short cs string."""
    cigar: list[tuple[int, str]] = []
    score = 0
    i, n = 0, len(cs)
    while i < n:
        op = cs[i]
        i += 1
        if op == ":":
            j = i
            while j < n and cs[j].isdigit():
                j += 1
            length = int(cs[i:j])
            i = j
            if cigar and cigar[-1][1] == "=":
                cigar[-1] = (cigar[-1][0] + length, "=")
            else:
                cigar.append((length, "="))
            score += _MATCH * length
        elif op == "*":
            i += 2  # reference base, query base
            if cigar and cigar[-1][1] == "X":
                cigar[-1] = (cigar[-1][0] + 1, "X")
            else:
                cigar.append((1, "X"))
            score -= _MISMATCH
        elif op in "+-":
            j = i
            while j < n and cs[j] not in ":*+-~":
                j += 1
            length = j - i
            i = j
            cigar.append((length, "I" if op == "+" else "D"))
            score -= min(_GAP_OPEN + _GAP_EXT * length, _GAP_OPEN2 + _GAP_EXT2 * length)
        else:
            raise ValueError(f"unexpected cs operation {op!r} in {cs[:50]!r}")
    return cigar, score


def align_cores(
    seqs: dict[str, str], params: CoreAlnParams
) -> dict[tuple[str, str], list[Block]]:
    """Pairwise alignments of the given sequences; {(query, target): [+ blocks]}.

    Each sequence is indexed once and the later sequences are mapped onto it.
    Primary and supplementary alignments are kept (the flanks of a large indel
    come back as separate blocks); secondary ones are not (in tandem repeats
    they are thousands of chains per pair). Single-threaded and deterministic.
    """
    names = list(seqs)
    blocks: dict[tuple[str, str], list[Block]] = defaultdict(list)
    for i, tn in enumerate(names[:-1]):
        aligner = mappy.Aligner(seq=seqs[tn], preset=params.preset, n_threads=1)
        for qn in names[i + 1 :]:
            for hit in aligner.map(seqs[qn], cs=True):
                if hit.strand != 1 or not hit.is_primary:
                    continue
                cigar, score = cigar_and_score_from_cs(hit.cs)
                blocks[(qn, tn)].append(
                    Block(
                        qs=hit.q_st,
                        qe=hit.q_en,
                        ts=hit.r_st,
                        te=hit.r_en,
                        score=score,
                        cigar=cigar,
                    )
                )
    return dict(blocks)


def best_colinear_chain(blocks: list[Block]) -> list[Block]:
    """Highest-scoring chain of blocks increasing on both sequences, no overlaps."""
    if not blocks:
        return []
    bl = sorted(blocks, key=lambda b: (b.qs, b.ts))
    best = [b.score for b in bl]
    prev = [-1] * len(bl)
    for i, bi in enumerate(bl):
        for j in range(i):
            bj = bl[j]
            if bj.qe <= bi.qs and bj.te <= bi.ts and best[j] + bi.score > best[i]:
                best[i] = best[j] + bi.score
                prev[i] = j
    i = max(range(len(bl)), key=lambda k: best[k])
    chain = []
    while i >= 0:
        chain.append(bl[i])
        i = prev[i]
    return chain[::-1]


@attrs.define
class PairAlignment:
    """A co-linear alignment of core q against core t.

    runs: (q, t, length) of each gap-free =/X stretch; mm_q/mm_t: mismatch
    positions; gaps: (q, t, qlen, tlen) of each I (qlen > 0), D (tlen > 0) and
    each stretch between two blocks (both may be > 0: unaligned on both).
    """

    q0: int
    q1: int
    t0: int
    t1: int
    runs: list[tuple[int, int, int]]
    mm_q: list[int]
    mm_t: list[int]
    gaps: list[tuple[int, int, int, int]]
    _starts: list[int] | None = attrs.field(default=None, eq=False, repr=False)

    @classmethod
    def from_chain(cls, chain: list[Block]) -> PairAlignment:
        runs: list[tuple[int, int, int]] = []
        mm_q: list[int] = []
        mm_t: list[int] = []
        gaps: list[tuple[int, int, int, int]] = []
        prev: Block | None = None
        for b in chain:
            if prev is not None and (b.qs > prev.qe or b.ts > prev.te):
                gaps.append((prev.qe, prev.te, b.qs - prev.qe, b.ts - prev.te))
            qp, tp = b.qs, b.ts
            for n, op in b.cigar:
                if op in "=XM":
                    if op == "X":
                        mm_q.extend(range(qp, qp + n))
                        mm_t.extend(range(tp, tp + n))
                    if (
                        runs
                        and runs[-1][0] + runs[-1][2] == qp
                        and runs[-1][1] + runs[-1][2] == tp
                    ):
                        r = runs[-1]
                        runs[-1] = (r[0], r[1], r[2] + n)
                    else:
                        runs.append((qp, tp, n))
                    qp += n
                    tp += n
                elif op == "I":
                    gaps.append((qp, tp, n, 0))
                    qp += n
                elif op == "D":
                    gaps.append((qp, tp, 0, n))
                    tp += n
            prev = b
        return cls(
            q0=chain[0].qs,
            q1=chain[-1].qe,
            t0=chain[0].ts,
            t1=chain[-1].te,
            runs=runs,
            mm_q=mm_q,
            mm_t=mm_t,
            gaps=gaps,
        )

    def inverted(self) -> PairAlignment:
        return PairAlignment(
            q0=self.t0,
            q1=self.t1,
            t0=self.q0,
            t1=self.q1,
            runs=[(t, q, n) for q, t, n in self.runs],
            mm_q=self.mm_t,
            mm_t=self.mm_q,
            gaps=[(t, q, tl, ql) for q, t, ql, tl in self.gaps],
        )

    def map_pos(self, pos: int, right: bool = False) -> int:
        """Position on t of position pos on q (a gap maps to its left/right anchor)."""
        if not self.runs:
            return self.t0
        if self._starts is None:
            self._starts = [r[0] for r in self.runs]
        i = bisect_right(self._starts, pos) - 1
        if i < 0:
            return self.runs[0][1]
        q0, t0, n = self.runs[i]
        if pos < q0 + n:
            return t0 + (pos - q0)
        if right and i + 1 < len(self.runs):
            return self.runs[i + 1][1]
        return t0 + n

    def window_differences(
        self, w0: int, w1: int, cancel_dist: int = 0
    ) -> tuple[int, int]:
        """(indel bases, mismatches) of the alignment inside [w0, w1) on q.

        A stretch unaligned on both sequences (between two blocks) counts
        max(qlen, tlen). Insertions and deletions count their length; with
        cancel_dist > 0, runs of them less than cancel_dist apart count their
        net length instead: inside a tandem repeat the aligner often writes one
        allele difference as alternating 2-bp insertions and deletions (seen:
        +13, six -2, five +2 within 300 bp, net +11), which are not differences
        between the haplotypes.
        """
        indel = 0
        run_sum = 0
        run_end = None
        for gq, _gt, ql, tl in self.gaps:
            if ql > 0:
                inside = gq < w1 and gq + ql > w0
            else:
                inside = w0 <= gq <= w1
            if not inside:
                continue
            if ql > 0 and tl > 0:
                indel += max(ql, tl)
                continue
            if cancel_dist <= 0:
                indel += ql + tl
                continue
            if run_end is not None and gq - run_end > cancel_dist:
                indel += abs(run_sum)
                run_sum = 0
            run_sum += ql - tl
            run_end = gq + ql
        indel += abs(run_sum)
        lo = bisect_right(self.mm_q, w0 - 1)
        hi = bisect_right(self.mm_q, w1 - 1)
        return indel, hi - lo


def project(aln: PairAlignment, start: int, end: int) -> tuple[int, int] | None:
    """[start, end) on q projected onto t, or None if it is not inside the chain."""
    if start < aln.q0 or end > aln.q1:
        return None
    ps = aln.map_pos(start)
    pe = aln.map_pos(end, right=True)
    return (ps, pe) if ps <= pe else (pe, ps)


def _overlaps(a0: int, a1: int, b0: int, b1: int, slack: int) -> bool:
    """Intervals [a0, a1] and [b0, b1] (points allowed) within slack of each other."""
    return a0 - slack <= b1 and b0 <= a1 + slack


@attrs.define
class PairDecision:
    #: the alignment covers both SVs with flanks
    evaluable: bool
    #: same allele: corresponding places, haplotypes agree across both SVs
    link: bool
    #: corresponding places, haplotypes differ there (different alleles)
    distinct: bool
    #: indel bases / SV size (lower is better)
    score: float
    detail: dict
    #: no corresponding places, but the haplotypes agree across both SVs: two
    #: placements of one event, or two events both haplotypes carry
    both_same: bool = False


def decide_pair(
    x: CoreSV,
    y: CoreSV,
    aln_xy: PairAlignment | None,
    len_x: int,
    len_y: int,
    params: CoreAlnParams,
    span_x: tuple[int, int] | None = None,
    span_y: tuple[int, int] | None = None,
    aln_yx: PairAlignment | None = None,
) -> PairDecision:
    """Alignment-based decision for composite x (on core A = x.key) and y (on B).

    1. Correspondence: x's placement range projected onto B overlaps y's (within
       link_slack), or y's projected onto A overlaps x's.
    2. Haplotype agreement: the A-B alignment across the hull of x's range and
       y's projection on A, plus `flank` on each side, has at most
       max(abs_tol, frac_tol * smaller size) indel bases (and the inserted bases
       of x at most max_mismatch_frac mismatches). The hull makes a difference
       anywhere between or around the two SVs count: in a long, imperfect VNTR
       a window around x alone can look identical while the other haplotype has
       extra units next to it.
    Evaluable only if both ranges project and the hull has min_flank aligned
    bases on both sides. One exception: when the reference spans of both cores
    (span_x, span_y) cover both SVs, the two cores hold the locus, and a range
    that does not project means the alignment breaks there (a large difference
    or an unalignable repeat): judged, not linked.
    """
    lo_ref = min(x.ref_start, y.ref_start)
    hi_ref = max(x.ref_end, y.ref_end)
    covered = (
        span_x is not None
        and span_y is not None
        and span_x[0] <= lo_ref
        and hi_ref <= span_x[1]
        and span_y[0] <= lo_ref
        and hi_ref <= span_y[1]
    )
    if aln_xy is None:
        return PairDecision(False, False, False, 1.0, {"reason": "no_alignment"})
    inv = aln_yx if aln_yx is not None else aln_xy.inverted()
    px = project(aln_xy, x.amb_start, x.amb_end)  # x on B
    py = project(inv, y.amb_start, y.amb_end)  # y on A
    detail = {
        "x_iv": (x.start, x.end, x.amb_start, x.amb_end),
        "y_iv": (y.start, y.end, y.amb_start, y.amb_end),
        "x_proj": px,
        "y_proj": py,
    }
    if px is None or py is None:
        detail["reason"] = "not_projected" + ("_covered" if covered else "")
        return PairDecision(covered, False, False, 1.0, detail)
    corr = _overlaps(
        px[0], px[1], y.amb_start, y.amb_end, params.link_slack
    ) or _overlaps(py[0], py[1], x.amb_start, x.amb_end, params.link_slack)
    lo = min(x.amb_start, py[0])
    hi = max(x.amb_end, py[1])
    if lo - aln_xy.q0 < params.min_flank or aln_xy.q1 - hi < params.min_flank:
        detail["reason"] = "no_flank"
        return PairDecision(False, False, False, 1.0, detail)
    w0 = max(aln_xy.q0, lo - params.flank)
    w1 = min(aln_xy.q1, hi + params.flank, len_x)
    indel, _ = aln_xy.window_differences(w0, w1, params.cancel_dist)
    _, mm = aln_xy.window_differences(x.start, max(x.end, x.start + 1))
    # tolerance from the smaller SV: a piece of a decomposed event matches the
    # whole with ~0 indel bases, so this costs nothing there, while a large SV
    # cannot lend its tolerance to a small one
    size = min(x.size, y.size)
    tol = max(params.abs_tol, params.frac_tol * size)
    same = indel <= tol
    if (
        same
        and x.end - x.start > 0
        and mm > params.max_mismatch_frac * (x.end - x.start) + 2
    ):
        same = False
    detail.update({
        "corr": corr,
        "indel": indel,
        "mm": mm,
        "window": (w0, w1),
        "same": same,
    })
    return PairDecision(
        evaluable=True,
        link=corr and same,
        distinct=corr and not same,
        score=indel / max(1, size),
        # without corresponding places only near-identity counts
        both_same=(not corr) and same and indel <= params.abs_tol,
        detail=detail,
    )


# --------------------------------------------------------------------------- #
# merging one candidate group
# --------------------------------------------------------------------------- #


@attrs.define
class GroupStats:
    groups: int = 0
    groups_aligned: int = 0
    alignment_seconds: float = 0.0
    #: the slowest group's alignment time (not summed by add)
    max_group_alignment_seconds: float = 0.0
    groups_too_large: int = 0
    cores_aligned: int = 0
    consensus_pairs_aligned: int = 0
    composite_pairs: int = 0
    evaluable_pairs: int = 0
    links_alignment: int = 0
    links_fallback: int = 0
    links_twin: int = 0
    same_consensus_cannot: int = 0
    same_consensus_pieces: int = 0
    blocks_off_diagonal: int = 0
    distinct_pairs: int = 0
    cannot_link_blocked: int = 0
    unplaced_composites: int = 0

    def add(self, other: GroupStats) -> None:
        for f in attrs.fields(GroupStats):
            if f.name == "max_group_alignment_seconds":
                self.max_group_alignment_seconds = max(
                    self.max_group_alignment_seconds, other.max_group_alignment_seconds
                )
            else:
                setattr(self, f.name, getattr(self, f.name) + getattr(other, f.name))


def _core_name(key: tuple[str, str]) -> str:
    return f"{key[0]}|{key[1]}"


def _consensus_strands(group: list[SVcomposite]) -> dict[tuple[str, str], bool]:
    """Reference strand of each consensus: the majority aln_is_reverse of its composites."""
    votes: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
    for svc in group:
        key = composite_consensus_key(svc)
        strand = composite_strand(svc)
        if key is not None and strand is not None:
            votes[key][int(strand)] += 1
    return {k: v[1] > v[0] for k, v in votes.items()}


def place_composites(
    group: list[SVcomposite],
    cores: dict[tuple[str, str], tuple[int, str]],
) -> tuple[list[CoreSV | None], dict[tuple[str, str], str]]:
    """Each composite's CoreSV (or None) and the oriented core of each consensus."""
    strands = _consensus_strands(group)
    oriented: dict[tuple[str, str], str] = {}
    placed: list[CoreSV | None] = []
    for svc in group:
        key = composite_consensus_key(svc)
        if key is None or key not in cores or key not in strands:
            placed.append(None)
            continue
        core_start, seq = cores[key]
        if key not in oriented:
            oriented[key] = revcomp(seq) if strands[key] else seq
        placed.append(
            core_interval_of_composite(svc, core_start, oriented[key], strands[key])
        )
    return placed, oriented


def core_reference_spans(
    composites: list[SVcomposite], placed: list[CoreSV | None]
) -> tuple[dict[tuple[str, str], tuple[int, int]], dict[tuple[str, str], int]]:
    """Reference span of each core (its consensus_aln_interval, most common
    value) and the summed SV sizes of each core's composites."""
    spans: dict[tuple[str, str], Counter] = defaultdict(Counter)
    drift: dict[tuple[str, str], int] = defaultdict(int)
    for svc, p in zip(composites, placed, strict=True):
        if p is None:
            continue
        for pattern in svc.svPatterns:
            for prim in pattern.SVprimitives:
                interval = prim.consensus_aln_interval
                if interval is not None:
                    a, b = interval[1], interval[2]
                    spans[p.key][(min(a, b), max(a, b))] += 1
        drift[p.key] += p.size
    return {k: c.most_common(1)[0][0] for k, c in spans.items()}, dict(drift)


def align_group_cores(
    oriented: dict[tuple[str, str], str],
    keys: set[tuple[str, str]],
    params: CoreAlnParams,
    stats: GroupStats,
    ref_start: dict[tuple[str, str], int] | None = None,
    drift: dict[tuple[str, str], int] | None = None,
    windows: dict[tuple[str, str], tuple[int, int]] | None = None,
) -> dict[tuple[tuple[str, str], tuple[str, str]], PairAlignment]:
    """Co-linear alignments between all pairs of the given cores (both orders).

    With windows (the hull of the placement ranges of each core's SVs) and
    params.crop_margin, only window +- crop_margin of each core is aligned; the
    blocks are returned in whole-core coordinates.

    With ref_start (reference position of each oriented core's first base) a
    block is kept only near the diagonal the reference placements imply:
    |(t - q) - (ref_start[q] - ref_start[t])| <= diagonal_band + drift[q] +
    drift[t] (drift: the indel bases the core's own SVs shift it by). This drops
    blocks to another copy of a duplicated or repeated sequence in the cores.
    """
    offsets: dict[str, int] = {}
    seqs: dict[str, str] = {}
    for k in sorted(keys):
        name = _core_name(k)
        start, end = 0, len(oriented[k])
        if params.crop_margin is not None and windows and k in windows:
            start = max(0, windows[k][0] - params.crop_margin)
            end = min(end, windows[k][1] + params.crop_margin)
        offsets[name] = start
        seqs[name] = oriented[k][start:end]
    if len(seqs) < 2:
        return {}
    if sum(len(s) for s in seqs.values()) > params.max_group_bp:
        stats.groups_too_large += 1
        return {}
    t0 = time.perf_counter()
    raw = align_cores(seqs, params)
    seconds = time.perf_counter() - t0
    stats.alignment_seconds += seconds
    stats.max_group_alignment_seconds = max(stats.max_group_alignment_seconds, seconds)
    stats.groups_aligned += 1
    stats.cores_aligned += len(seqs)
    by_name = {_core_name(k): k for k in keys}
    out: dict[tuple[tuple[str, str], tuple[str, str]], PairAlignment] = {}
    for (qn, tn), blocks in raw.items():
        if qn == tn:
            continue
        oq, ot = offsets[qn], offsets[tn]
        if oq or ot:
            blocks = [
                Block(b.qs + oq, b.qe + oq, b.ts + ot, b.te + ot, b.score, b.cigar)
                for b in blocks
            ]
        if ref_start is not None:
            qk0, tk0 = by_name[qn], by_name[tn]
            if qk0 in ref_start and tk0 in ref_start:
                expected = ref_start[qk0] - ref_start[tk0]
                band = (
                    params.diagonal_band
                    + (drift or {}).get(qk0, 0)
                    + (drift or {}).get(tk0, 0)
                )
                kept = [b for b in blocks if abs((b.ts - b.qs) - expected) <= band]
                stats.blocks_off_diagonal += len(blocks) - len(kept)
                blocks = kept
        chain = best_colinear_chain(blocks)
        if not chain:
            continue
        aln = PairAlignment.from_chain(chain)
        qk, tk = by_name[qn], by_name[tn]
        if (qk, tk) in out:
            continue
        out[(qk, tk)] = aln
        out[(tk, qk)] = aln.inverted()
        stats.consensus_pairs_aligned += 1
    return out


def merge_same_type_with_core_alignments(
    composites: list[SVcomposite],
    placed: list[CoreSV | None],
    oriented: dict[tuple[str, str], str],
    alignments: dict[tuple[tuple[str, str], tuple[str, str]], PairAlignment],
    old_rule: Callable[[SVcomposite, SVcomposite], bool],
    params: CoreAlnParams,
    stats: GroupStats,
    pair_log: list[dict] | None = None,
    spans: dict[tuple[str, str], tuple[int, int]] | None = None,
) -> list[SVcomposite]:
    """Union of composites of one SV type: alignment links, old rule, constraints.

    The alignment decides every pair it can judge (evaluable), the pairwise rule
    the others. Links are applied best first (alignment links by their
    divergence, then the pairwise rule's); a link is skipped when it would put
    two composites of one sample from different consensuses, or two events of
    one consensus, into one record without a direct alignment link.
    """
    n = len(composites)
    if n == 0:
        return []
    spans = spans or {}
    links: list[tuple[float, int, int]] = []
    cannot: set[tuple[int, int]] = set()
    decisions: dict[tuple[int, int], PairDecision | None] = {}
    # represented[(i, key)]: composite i lands on a composite of consensus key
    # that is present there (an x_on_y with the haplotypes agreeing)
    represented: set[tuple[int, tuple[str, str]]] = set()
    for i in range(n):
        for j in range(i + 1, n):
            pa, pb = placed[i], placed[j]
            if pa is not None and pb is not None and pa.key == pb.key:
                continue  # one haplotype: two composites are two events
            dec: PairDecision | None = None
            if pa is not None and pb is not None:
                aln = alignments.get((pa.key, pb.key))
                dec = decide_pair(
                    pa,
                    pb,
                    aln,
                    len(oriented[pa.key]),
                    len(oriented[pb.key]),
                    params,
                    spans.get(pa.key),
                    spans.get(pb.key),
                    alignments.get((pb.key, pa.key)),
                )
                if dec.link:
                    represented.add((i, pb.key))
                    represented.add((j, pa.key))
            decisions[(i, j)] = dec
    for (i, j), dec in decisions.items():
        a, b = composites[i], composites[j]
        pa, pb = placed[i], placed[j]
        stats.composite_pairs += 1
        evaluable = dec is not None and dec.evaluable
        # the pairwise rule decides the pairs the alignment cannot judge; it is
        # evaluated for the others only for the pair log
        old = old_rule(a, b) if (not evaluable or pair_log is not None) else None
        # the haplotypes agree across both SVs, the SVs do not land on each
        # other, and neither is linked to another composite of the other
        # consensus: the same haplotype difference placed differently by the two
        # consensus-to-reference alignments (the haplotypes carry one event
        # each way, so x and y are its two representations)
        unrepresented_twin = (
            params.link_twins
            and evaluable
            and dec.both_same
            and (i, pb.key) not in represented
            and (j, pa.key) not in represented
        )
        aln_link = evaluable and (dec.link or unrepresented_twin)
        if evaluable:
            stats.evaluable_pairs += 1
            if dec.link:
                stats.links_alignment += 1
            elif unrepresented_twin:
                stats.links_twin += 1
            if dec.distinct:
                stats.distinct_pairs += 1
            link = aln_link
        else:
            link = bool(old)
            if link:
                stats.links_fallback += 1
        if link:
            if aln_link:
                score = dec.score + (0.5 if not dec.link else 0.0)
            else:
                # links of the pairwise rule after the alignment's, closest in
                # size first
                score = 1.0 + _size_distance(a, b)
            links.append((score, i, j))
        # two consensuses of one sample are two haplotypes (or two assemblies of
        # one): their composites share a record only if linked directly, never
        # through partners (the transitive form of the haplotype gate)
        if (
            not link
            and _sample_of(a) == _sample_of(b)
            and _consensus_ids(a) != _consensus_ids(b)
        ):
            cannot.add((i, j))
        if pair_log is not None:
            pair_log.append({
                "a": _pair_log_id(a),
                "b": _pair_log_id(b),
                "size_a": a.get_size(),
                "size_b": b.get_size(),
                "old": old,
                "evaluable": evaluable,
                "link_aln": bool(dec.link) if dec is not None else None,
                "distinct": bool(dec.distinct) if dec is not None else None,
                "both_same": bool(dec.both_same) if dec is not None else None,
                "twin": bool(unrepresented_twin),
                "final": link,
                **(dict(dec.detail) if dec is not None else {}),
            })
    stats.unplaced_composites += sum(1 for p in placed if p is None)
    # Two composites of one consensus (same sample and consensusID) are two
    # events on one haplotype. They may share a record only as pieces of one
    # allele that another consensus carries in one piece: both are linked by
    # the alignment (corresponding places, agreeing haplotypes) to the same
    # partner composite. Any other path (the pairwise rule's links, twins, links
    # to different partners) must not bridge them into one record.
    aln_partners: dict[int, set[int]] = defaultdict(set)
    for (i, j), dec in decisions.items():
        if dec is not None and dec.evaluable and dec.link:
            aln_partners[i].add(j)
            aln_partners[j].add(i)
    by_consensus: dict[tuple[str, frozenset[str]], list[int]] = defaultdict(list)
    for i, svc in enumerate(composites):
        sample = _sample_of(svc)
        if sample is not None:
            by_consensus[(sample, _consensus_ids(svc))].append(i)
    for idxs in by_consensus.values():
        for u, v in combinations(idxs, 2):
            if aln_partners[u] & aln_partners[v]:
                stats.same_consensus_pieces += 1
            else:
                cannot.add((min(u, v), max(u, v)))
                stats.same_consensus_cannot += 1
    uf = UnionFind(range(n))
    members: dict[int, set[int]] = {i: {i} for i in range(n)}
    for _score, i, j in sorted(links):
        ri, rj = uf.find(i), uf.find(j)
        if ri == rj:
            continue
        mi, mj = members[ri], members[rj]
        if any((min(u, v), max(u, v)) in cannot for u in mi for v in mj):
            stats.cannot_link_blocked += 1
            continue
        uf.union(ri, rj)
        r = uf.find(ri)
        merged = mi | mj
        members.pop(ri, None)
        members.pop(rj, None)
        members[r] = merged
    out: list[SVcomposite] = []
    for cc in uf.get_connected_components(allow_singletons=True):
        patterns = [p for idx in cc for p in composites[idx].svPatterns]
        out.append(SVcomposite.from_SVpatterns(svPatterns=patterns))
    return out


def _size_distance(a: SVcomposite, b: SVcomposite) -> float:
    sa, sb = abs(a.get_size()), abs(b.get_size())
    return abs(sa - sb) / max(sa, sb, 1)


def guarded_union(
    composites: list[SVcomposite], rule: Callable[[SVcomposite, SVcomposite], bool]
) -> list[SVcomposite]:
    """The pairwise rule's union with the haplotype gate made transitive.

    For the types the alignment does not judge (inversions): two composites of
    one sample (the same or different consensuses) whose pair the rule rejects
    never end up in one record; accepted pairs are applied closest in size
    first (as --merge-cannot-link of the D3 study).
    """
    n = len(composites)
    if n < 2:
        return list(composites)
    accepted: list[tuple[float, int, int]] = []
    cannot: set[tuple[int, int]] = set()
    for i in range(n):
        for j in range(i + 1, n):
            a, b = composites[i], composites[j]
            if rule(a, b):
                accepted.append((_size_distance(a, b), i, j))
            elif {p.samplename for p in a.svPatterns} & {
                p.samplename for p in b.svPatterns
            }:
                cannot.add((i, j))
    uf = UnionFind(range(n))
    members: dict[int, set[int]] = {i: {i} for i in range(n)}
    for _d, i, j in sorted(accepted):
        ri, rj = uf.find(i), uf.find(j)
        if ri == rj:
            continue
        if any(
            (min(u, v), max(u, v)) in cannot for u in members[ri] for v in members[rj]
        ):
            continue
        uf.union(ri, rj)
        r = uf.find(ri)
        merged = members.pop(ri) | members.pop(rj)
        members[r] = merged
    return [
        SVcomposite.from_SVpatterns(
            svPatterns=[p for idx in cc for p in composites[idx].svPatterns]
        )
        for cc in uf.get_connected_components(allow_singletons=True)
    ]


def _sample_of(svc: SVcomposite) -> str | None:
    samples = {p.samplename for p in svc.svPatterns}
    return next(iter(samples)) if len(samples) == 1 else None


def _consensus_ids(svc: SVcomposite) -> frozenset[str]:
    return frozenset(p.consensusID for p in svc.svPatterns)


def _pair_log_id(svc: SVcomposite) -> str:
    keys = sorted({f"{p.samplename}:{p.consensusID}" for p in svc.svPatterns})
    chrom, pos = svc.ref_start
    return f"{svc.sv_type.get_sv_type()}@{chrom}:{pos}[{','.join(keys)}]"


def merge_group_with_core_alignments(
    group: list[SVcomposite],
    cores: dict[tuple[str, str], tuple[int, str]],
    old_rule_ins: Callable[[SVcomposite, SVcomposite], bool],
    old_rule_del: Callable[[SVcomposite, SVcomposite], bool],
    params: CoreAlnParams,
    stats: GroupStats,
    pair_log: list[dict] | None = None,
) -> tuple[list[SVcomposite], list[SVcomposite]]:
    """(merged INS and DEL composites, the group's other composites untouched)."""
    stats.groups += 1
    ins = [
        svc for svc in group if issubclass(svc.sv_type, SVpatterns.SVpatternInsertion)
    ]
    dels = [
        svc for svc in group if issubclass(svc.sv_type, SVpatterns.SVpatternDeletion)
    ]
    rest = [
        svc
        for svc in group
        if not issubclass(svc.sv_type, SVpatterns.SVpatternInsertion)
        and not issubclass(svc.sv_type, SVpatterns.SVpatternDeletion)
    ]
    indels = ins + dels
    placed, oriented = place_composites(indels, cores)
    keys_ins = {p.key for p in placed[: len(ins)] if p is not None}
    keys_del = {p.key for p in placed[len(ins) :] if p is not None}
    keys = keys_ins | keys_del
    alignments = {}
    spans, drift = core_reference_spans(indels, placed)
    if len(keys_ins) > 1 or len(keys_del) > 1:
        windows: dict[tuple[str, str], tuple[int, int]] = {}
        for p in placed:
            if p is not None:
                w = windows.get(p.key, (p.amb_start, p.amb_end))
                windows[p.key] = (min(w[0], p.amb_start), max(w[1], p.amb_end))
        alignments = align_group_cores(
            oriented,
            keys,
            params,
            stats,
            {k: v[0] for k, v in spans.items()},
            drift,
            windows,
        )
    merged = merge_same_type_with_core_alignments(
        ins,
        placed[: len(ins)],
        oriented,
        alignments,
        old_rule_ins,
        params,
        stats,
        pair_log,
        spans,
    ) + merge_same_type_with_core_alignments(
        dels,
        placed[len(ins) :],
        oriented,
        alignments,
        old_rule_del,
        params,
        stats,
        pair_log,
        spans,
    )
    return merged, rest
