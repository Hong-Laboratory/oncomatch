import numpy as np
import pandas as pd
from typing import Callable, Dict, List, NamedTuple, Optional, Tuple

# ---------------------------------------------------------------------------
# ProtocolSelector – main public interface
# ---------------------------------------------------------------------------

class ProtocolSelector:
    """
    Many cancer treatment are made up of non-cyclical
    regimens. Goal here is to stitch together multiple cycles
    into treatment protocols if applicable.

    Class does this using sequence alignment
    and a segmentation DP,

    Parameters
    ----------
    regimen_data : data_model object used throughout pipeline


    gap_penalty : float  (≤ 0)
        Penalty applied per gap in either sequence during alignment.
        Default ``-1.0``.

    post_termination_penalty : float  (≤ gap_penalty)
        Additional per-cycle penalty for observed cycles that occur after
        the last defined step of a **finite** protocol.  Has no effect on
        indefinite protocols or ``"local"`` mode.  Default ``-2.0``.

    protocol_switch_penalty : float  (< 0)
        Score added each time the assigned protocol changes between two
        adjacent segments.  Decrease this to discourage frequent switching.
        Default ``-1``.

    min_segment_length : int  (≥ 1)
        Minimum number of observed cycles that must form a segment.
        Default ``1``.

    max_repeats : int or None
        Maximum number of separate segments a **finite** protocol may
        occupy.  Set to ``1`` (default) to prevent the segmentation DP
        from "restarting" a finished course.  Set higher if multiple
        courses of the same protocol are expected.  ``None`` = unlimited.
        Ignored for indefinite protocols.

    match : float
        Substitution score when the observed cycle name matches the
        protocol cycle name.  Default ``2.0``.

    mismatch : float
        Substitution score when names differ.  Default ``-1.0``.

    score_fn : callable or None
        Custom substitution scoring function with signature::

            score_fn(cycle_row: pd.Series, protocol_cycle: str) -> float

        If ``None`` (default), ``default_match_score`` is used, which
        compares ``cycle_row[self.cycle_col]`` to ``protocol_cycle`` and
        returns ``self.match`` or ``self.mismatch``.

    """

    def __init__(
        self,
        regimen_data: pd.DataFrame,
        gap_penalty: float = -0.25,
        insertion_penalty = -0.25,
        incomplete_penalty: float = -0.0001, ###  reallly just to choose shorter protocol if identifcal
        protocol_switch_penalty: float = -0.70,
        protocol_completion_bonus: float = 0,
        match: float = 1.0,
        mismatch: float = -1.5,
        min_segment_length: int = 1,
        max_repeats: Optional[int] = 1,
        score_fn: Optional[Callable] = None,
        cycle_col: str = 'Regimen_index',
        similarity_threshold: float = 0.85
    ) -> None:

        self.regimen_data            = regimen_data
        self.cycle_col               = cycle_col
        self.gap_penalty              = gap_penalty
        self.insertion_penalty        = insertion_penalty
        self.protocol_switch_penalty    = protocol_switch_penalty
        self.protocol_completion_bonus  = protocol_completion_bonus
        self.incomplete_penalty         = incomplete_penalty
        self.min_segment_length         = min_segment_length
        self.max_repeats             = max_repeats
        self.match                   = match
        self.mismatch                = mismatch
        self.score_fn                = score_fn
        self.similarity_threshold    = similarity_threshold

    def _get_score_fn(self) -> Callable:
        """
        Return the active scoring function with signature:
            score_fn(observed_cycle: str, protocol_cycle: str) -> float

        If self.score_fn is set it is returned directly — use this to plug in
        fully custom scoring logic.

        Default behaviour:
          - Exact match                     → self.match
          - Mismatch with similarity score  → self.mismatch + sim * (self.match - self.mismatch)
                                              (linearly interpolated; sim=1 → match, sim=0 → mismatch)
          - Mismatch, cycle absent from
            similarity matrix               → self.mismatch

        The similarity matrix is self.regimen_data.protocol_similarity, a square
        DataFrame indexed and columned by cycle ID.  Only off-diagonal pairs
        (obs != proto) are looked up; exact matches always return self.match.
        """
        if self.score_fn is not None:
            return self.score_fn

        match    = self.match
        mismatch = self.mismatch
        sim_matrix = getattr(self.regimen_data, "protocol_similarity", None)

        if sim_matrix is None:
            # No similarity matrix available — plain match/mismatch
            return lambda obs_cycle, proto_cycle: (
                match if str(obs_cycle) == str(proto_cycle) else mismatch
            )

        def _score(obs_cycle: str, proto_cycle: str) -> float:
            if obs_cycle == proto_cycle:
                return match
            # Look up similarity; fall back to mismatch if either cycle is absent
            try:
                sim = float(sim_matrix.loc[obs_cycle, proto_cycle])
            except KeyError:
                return mismatch
            # Linearly interpolate: sim=0 → mismatch, sim=1 → match
            return mismatch + sim**2 * (match - mismatch)

        return _score

    def _run(self, df: pd.DataFrame) -> pd.DataFrame:
        """Core logic: align a single contiguous DataFrame to self.protocols."""
        if df.empty:
            raise ValueError("Input DataFrame is empty.")

        candidate_protocols = self._extract_protocols(df[self.cycle_col])
        if len(candidate_protocols) == 0:
            return None
            raise ValueError("No protocols have been set.")

        ### things work to here

        observed_cycles: List[str] = df[self.cycle_col].tolist()
        observed_names = [(self.regimen_data.RG_uniq.loc[x].Common_name,x) for x in observed_cycles]
        segments = _segment_and_assign(
            observed_cycles,
            candidate_protocols,
            self._get_score_fn(),
            gap_penalty               = self.gap_penalty,
            insertion_penalty         = self.insertion_penalty,
            protocol_switch_penalty   = self.protocol_switch_penalty,
            match                     = self.match,
            mismatch                  = self.mismatch,
            protocol_completion_bonus = self.protocol_completion_bonus,
            incomplete_penalty        = self.incomplete_penalty,
            min_segment_length        = self.min_segment_length,
        )
        segment_names = [self.regimen_data.Protocol_RG.loc[s.protocol_name].Common_Name for s in segments]
        out = _flatten_segments(segments, df, len(observed_cycles))
        #### keep the substitution cycle-id
        out.loc[pd.isnull(out.protocol_cycle),'protocol_cycle'] = out.Cycle_index[pd.isnull(out.protocol_cycle)]
        try:
            out['protocol_cycle_name'] = [self.regimen_data.RG_uniq.loc[x].Common_name if not pd.isnull(x) else None
                        for x in out['protocol_cycle']]
        except KeyError:
            x = 1
        return out

    def _extract_protocols(self, ordered_cycles):
        '''
        Identifies possible protocols, converts format of data
        from dataframe to dict.

        For each observed cycle, includes protocols containing that cycle
        directly AND protocols containing any cycle whose similarity to the
        observed cycle exceeds self.similarity_threshold.  This ensures that
        mislabelled cycles (recorded as a similar-but-wrong cycle) still
        surface the correct candidate protocols.
        '''
        sim_matrix = getattr(self.regimen_data, "protocol_similarity", None)

        similar_cycles = set()
        for oo in ordered_cycles:
            # Always include the cycle itself
            similar_cycles.add(oo)
            # Add any cycle in the similarity matrix above the threshold
            if sim_matrix is not None and oo in sim_matrix.index:
                row = sim_matrix.loc[oo]
                similar_cycles.update(row.index[row > self.similarity_threshold].tolist())

        protocol_indices = set(
            xx
            for cc in similar_cycles
            if cc in self.regimen_data.cycle2protocol
            for xx in self.regimen_data.cycle2protocol[cc]
        )
        protocol_df = self.regimen_data.protocol_rg_df.loc[sorted(protocol_indices)]
        protocols = {indx: list(row["Index_Order"]) for indx, row in protocol_df.iterrows()}
        simplest_first = sorted(protocols, key=lambda indx: (len(set(_defined_cycles(protocols[indx]))),
                                                             len(_defined_cycles(protocols[indx])), indx))
        return {indx: protocols[indx] for indx in simplest_first}


    def assign(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Assign protocols to every row (a cycle) in ``df``

        Parameters
        ----------
        df : pd.DataFrame
            One row per observed treatment cycle.  Must contain at least
            the column named by ``self.cycle_col``.
        protocols: list of possible protocols

        Returns
        -------
        pd.DataFrame
            A copy of ``df`` with five extra columns:

            ``assigned_protocol``
                Protocol name for this cycle's segment.
            ``protocol_cycle``
                Protocol step this cycle aligned to (``None`` = gap or
                post-termination).
            ``protocol_position``
                Position of that step in the protocol's list of cycles (``None``
                when ``protocol_cycle`` is ``None``); lets per-position data such
                as dose references be looked up.
            ``post_termination``
                ``True`` if this cycle falls after the end of a finite
                protocol segment.
            ``segment_id``
                Integer (0-based) segment index; cycles with the same
                value belong to the same protocol run.
            ``segment_score``
                Alignment score for the segment this cycle belongs to.
        """
        return self._run(df)



    def __repr__(self) -> str:
        proto_summary = ", ".join(
            f"{k!r}({'finite' if _is_finite(v) else 'indefinite'})"
            for k, v in self.protocols.items()
        )
        return (
            f"ProtocolSelector(\n"
            f"  protocols      = {{{proto_summary}}},\n"
            f"  mode           = {self.mode!r},\n"
            f"  cycle_col      = {self.cycle_col!r},\n"
            f"  gap_penalty    = {self.gap_penalty},\n"
            f"  switch_penalty = {self.protocol_switch_penalty},\n"
            f"  min_seg_len    = {self.min_segment_length},\n"
            f"  max_repeats    = {self.max_repeats},\n"
            f"  match          = {self.match},\n"
            f"  mismatch       = {self.mismatch},\n"
            f"  score_fn       = {'custom' if self.score_fn else 'default'},\n"
            f")"
        )




def _is_finite(protocol: List[Optional[str]]) -> bool:
    return (len(protocol) > 0) and protocol[-1] is None


def _defined_cycles(protocol: List[Optional[str]]) -> List[str]:
    return [c for c in protocol if c is not None]


def default_match_score(
    cycle_row: pd.Series,
    protocol_cycle: str,
    cycle_col: str = "cycle_name",
    match: float = 2.0,
    mismatch: float = -1.0,
) -> float:
    """Reward for matching cycle names; penalty for mismatching."""
    return match if str(cycle_row[cycle_col]) == str(protocol_cycle) else mismatch


class AlignResult(NamedTuple):
    score: float
    assigned_cycles: List[Optional[str]]
    assigned_indices: List[Optional[int]]
    post_termination: List[bool]


def align(
    observed_cycles: List[str],
    protocol: List[Optional[str]],
    score_fn: Callable,
    gap_penalty: float = -1.0,
    insertion_penalty: float = -2.0,
    match: float = 2.0,
    mismatch: float = -1.0,
) -> AlignResult:
    """
    Align ``observed_cycles`` to ``protocol`` using the chosen algorithm.

    Parameters
    ----------
    observed_cycles          : list[pd.Series] for the subsequence to align
    protocol                 : list[str|None]; trailing None = finite protocol
    score_fn                 : callable(row, protocol_cycle_name) -> float
    mode                     : ``"global"``, ``"local"``, ``"semiglobal"``,
                               or ``"prefix"``
    gap_penalty              : penalty per gap (both sequences)
    post_termination_penalty : per-cycle penalty past end of finite protocol
                               (applies in global, semiglobal, and prefix modes)

    """
    finite  = _is_finite(protocol)
    defined = _defined_cycles(protocol)
    n, m    = len(observed_cycles), len(defined)

    if n == 0:
        return AlignResult(0.0, [], [], [])

    # Substitution matrix (n × m).  For indefinite protocols a self-loop
    # is applied to the last column after each row (see DP fill below).
    sub = np.empty((n, m))
    for i, obs_cycle in enumerate(observed_cycles):
        for j, proto_cycle in enumerate(defined):
            sub[i, j] = score_fn(obs_cycle, proto_cycle)

    up_pen = np.where(sub == match, insertion_penalty, insertion_penalty + sub)


    # ------------------------------------------------------------------
    # Initialisation
    # ------------------------------------------------------------------
    dp = np.full((n + 1, m + 1), -np.inf)
    tb = np.zeros((n + 1, m + 1), dtype=np.int8)

    dp[0, 0] = 0.0
    # Col 0: each unmatched observed cycle costs insertion_penalty
    # (a cycle before the protocol starts is always foreign)
    col0_pen = insertion_penalty + mismatch
    dp[1:, 0] = np.arange(1, n + 1) * col0_pen
    tb[1:, 0] = 1
    # Row 0: each skipped leading protocol cycle costs gap_penalty
    dp[0, 1:] = np.arange(1, m + 1) * gap_penalty
    tb[0, 1:] = 2


    # ------------------------------------------------------------------
    # Fill – row-by-row vectorised.
    # For each observed cycle i we compute all m protocol columns at once.
    # ------------------------------------------------------------------
    for i in range(1, n + 1):
        # Diagonal: dp[i-1, j-1] + sub[i-1, j-1]  for j=1..m
        diag = dp[i - 1, :-1] + sub[i - 1]          # shape (m,)

        # Up: dp[i-1, j] + up_pen[i-1, j-1]  for j=1..m
        up   = dp[i - 1, 1:] + up_pen[i - 1]        # shape (m,)

        # Left: dp[i, j-1] + gap_penalty  for j=1..m
        # This depends on dp[i, 0..m-1] which we fill left-to-right below.
        # We compute best_du = max(diag, up) first, then scan left.
        best_du = np.maximum(diag, up)
        tb_du   = np.where(diag >= up, np.int8(0), np.int8(1))

        # Left-scan: dp[i, j] = max(best_du[j], dp[i, j-1] + gap_penalty)
        # This is a sequential prefix-max that can't be fully vectorised,
        # but it's a single Python loop over m (protocol length), not n×m.
        row    = np.empty(m + 1)
        row_tb = np.empty(m + 1, dtype=np.int8)
        row[0] = dp[i, 0]
        for j in range(m):
            left = row[j] + gap_penalty
            if best_du[j] >= left:
                row[j + 1] = best_du[j]
                row_tb[j + 1] = tb_du[j]
            else:
                row[j + 1] = left
                row_tb[j + 1] = 2

        dp[i, :] = row
        tb[i, 1:] = row_tb[1:]

        # Self-loop at last column for indefinite protocols: an observed cycle
        # that arrives after all m defined positions are consumed scores against
        # defined[-1] (diagonal) and stays at column m.  This keeps the DP at
        # O(n × m) while correctly rewarding continuation of the trailing cycle.
        # tb code 3 = self-loop diagonal (handled in traceback below).
        if not finite and m > 0:
            self_loop = dp[i - 1, m] + sub[i - 1, m - 1]
            if self_loop > dp[i, m]:
                dp[i, m] = self_loop
                tb[i, m] = 3

    # ------------------------------------------------------------------
    # Identify traceback start cell
    # ------------------------------------------------------------------
    start_j = int(np.argmax(dp[n, :]))

    # ------------------------------------------------------------------
    # Traceback
    # ------------------------------------------------------------------
    aligned_obs: List[Optional[int]] = []
    aligned_pro: List[Optional[int]] = []

    i, j = n, start_j
    while i > 0 or j > 0:
        t = tb[i, j]
        if i == 0:
            aligned_obs.append(None); aligned_pro.append(j - 1); j -= 1
        elif j == 0:
            aligned_obs.append(i - 1); aligned_pro.append(None); i -= 1
        elif t == 3:
            # Self-loop: observed cycle matched against defined[-1], j stays
            aligned_obs.append(i - 1); aligned_pro.append(j - 1); i -= 1
        elif t == 0:
            aligned_obs.append(i - 1); aligned_pro.append(j - 1); i -= 1; j -= 1
        elif t == 1:
            aligned_obs.append(i - 1); aligned_pro.append(None); i -= 1
        else:
            aligned_obs.append(None); aligned_pro.append(j - 1); j -= 1

    aligned_obs.reverse()
    aligned_pro.reverse()

    # ------------------------------------------------------------------
    # Build per-observed-cycle results
    # ------------------------------------------------------------------
    obs_to_pro = {oi: pi for oi, pi in zip(aligned_obs, aligned_pro) if oi is not None}

    assigned_cycles  = [
        defined[obs_to_pro[k]] if obs_to_pro.get(k) is not None else None
        for k in range(n)
    ]
    assigned_indices = [obs_to_pro.get(k) for k in range(n)]

    post_term = [False] * n
    if finite:
        j_tracker = 0
        for oi, pi in zip(aligned_obs, aligned_pro):
            if pi is not None:
                j_tracker = pi + 1
            if oi is not None and pi is None and j_tracker >= m:
                post_term[oi] = True

    return AlignResult(float(dp[n, start_j]), assigned_cycles, assigned_indices, post_term)


# ---------------------------------------------------------------------------
# Prefix-score helper
# ---------------------------------------------------------------------------

def _align_prefix_scores(
    observed_cycles: List[str],
    protocol: List[Optional[str]],
    score_fn: Callable,
    gap_penalty: float = -1.0,
    insertion_penalty: float = -2.0,
    match: float = 2.0,
    mismatch: float = -1.0,
) -> List[Tuple[float, bool, int]]:
    """
    Run one prefix-alignment DP pass and return, for every observed prefix
    length 0..n, a tuple of (score, reached_end).

    score       : best alignment score for observed_cycles[:k]
    reached_end : True when the best traceback column is m, meaning the
                  alignment consumed all defined protocol positions —
                  equivalent to the observed sequence reaching the None
                  sentinel that marks the end of a finite protocol.

    Uses a single DP pass instead of k separate align() calls, reducing
    work from O(n^2 * m) to O(n * m) per (start, protocol) pair.
    """
    finite  = _is_finite(protocol)
    defined = _defined_cycles(protocol)
    n, m    = len(observed_cycles), len(defined)

    if n == 0:
        return [(0.0, finite and m == 0, m)]

    sub = np.empty((n, m))
    for i, obs_cycle in enumerate(observed_cycles):
        for j, proto_cycle in enumerate(defined):
            sub[i, j] = score_fn(obs_cycle, proto_cycle)

    up_pen = np.where(sub == match, insertion_penalty, insertion_penalty + sub)

    dp = np.full((n + 1, m + 1), -np.inf)
    tb = np.zeros((n + 1, m + 1), dtype=np.int8)

    dp[0, 0] = 0.0
    col0_pen = insertion_penalty + mismatch
    dp[1:, 0] = np.arange(1, n + 1) * col0_pen
    tb[1:, 0] = 1
    dp[0, 1:] = np.arange(1, m + 1) * gap_penalty
    tb[0, 1:] = 2

    # Each entry is (score, reached_end, unused_positions) where:
    #   reached_end      : True when best_j == m (None sentinel reached)
    #   unused_positions : m - best_j (protocol positions not consumed)
    # prefix length 0 has m unused positions (none consumed yet).
    results: List[Tuple[float, bool, int]] = [(0.0, finite and m == 0, m)]

    for i in range(1, n + 1):
        diag    = dp[i - 1, :-1] + sub[i - 1]
        up      = dp[i - 1, 1:]  + up_pen[i - 1]
        best_du = np.maximum(diag, up)
        tb_du   = np.where(diag >= up, np.int8(0), np.int8(1))

        row    = np.empty(m + 1)
        row_tb = np.empty(m + 1, dtype=np.int8)
        row[0] = dp[i, 0]
        for j in range(m):
            left = row[j] + gap_penalty
            if best_du[j] >= left:
                row[j + 1] = best_du[j]
                row_tb[j + 1] = tb_du[j]
            else:
                row[j + 1] = left
                row_tb[j + 1] = 2

        dp[i, :] = row
        tb[i, 1:] = row_tb[1:]

        if not finite and m > 0:
            self_loop = dp[i - 1, m] + sub[i - 1, m - 1]
            if self_loop > dp[i, m]:
                dp[i, m] = self_loop
                tb[i, m] = 3

        best_j = int(np.argmax(dp[i, :]))
        # reached_end is only meaningful for finite protocols — for indefinite
        # protocols the self-loop keeps best_j at m, but there is no None
        # sentinel to reach so the completion bonus should never apply.
        results.append((float(dp[i, best_j]), finite and best_j == m, m - best_j))

    return results


# ---------------------------------------------------------------------------
# Segmentation DP
# ---------------------------------------------------------------------------

class SegmentResult(NamedTuple):
    protocol_name: str
    start: int
    end: int
    align_score: float
    assigned_cycles: List[Optional[str]]
    assigned_indices: List[Optional[int]]
    post_termination: List[bool]


def _segment_and_assign(
    observed: List[str],
    protocols: Dict[str, List[Optional[str]]],
    score_fn: Callable,
    gap_penalty: float,
    insertion_penalty: float,
    protocol_switch_penalty: float,
    match: float,
    mismatch: float,
    protocol_completion_bonus: float,
    incomplete_penalty: float,
    min_segment_length: int,
) -> List[SegmentResult]:
    """
    Partition ``observed`` into contiguous segments, each assigned to a
    protocol, maximising total alignment score.
    """
    n = len(observed)
    if n == 0:
        return []

    proto_names = list(protocols.keys())
    proto_list  = [protocols[p] for p in proto_names]
    P = len(proto_names)

    # Cap the number of align() calls per (s, p): once the observed slice
    # is longer than the protocol, scores extend analytically without
    # re-running the full DP.
    #   Indefinite: each extra cycle adds sf(observed[e], defined[-1])
    #   Finite:     each extra cycle adds gap_penalty (prefix skips it)
    # We align up to s + proto_len, then extend the score numerically.
    # full_cache is populated lazily (only for segments used in traceback).
    max_proto_len = max(
        (len(_defined_cycles(proto_list[p])) for p in range(P)),
        default=1,
    )

    proto_finite = [_is_finite(proto_list[p]) for p in range(P)]

    score_cache: Dict[Tuple[int, int, int], float] = {}

    for s in range(n):
        for p in range(P):
            proto   = proto_list[p]
            defined = _defined_cycles(proto)
            m       = len(defined)
            finite  = _is_finite(proto)
            cap     = min(n, s + max_proto_len)

            # _align_prefix_scores() runs ONE DP pass over observed[s:cap]
            # and returns the best achievable score for every prefix length
            # 0..cap-s.  This replaces up to max_proto_len separate align()
            # calls with a single pass, reducing total align-equivalent work
            # from O(n * max_proto_len * P) to O(n * P) DP passes.
            prefix_results = _align_prefix_scores(
                observed[s:cap], proto, score_fn,
                gap_penalty=gap_penalty,
                insertion_penalty=insertion_penalty,
                match=match,
                mismatch=mismatch,
            )
            for e in range(s + min_segment_length, cap + 1):
                score, reached_end, unused = prefix_results[e - s]
                score_cache[(s, e, p)] = (score, reached_end, unused)

            # Extend scores analytically for e > cap without re-running DP
            ### if extra protocols after end of segment
            if cap < n:
                tail_score, _, _ = score_cache[(s, cap, p)]
                for e in range(cap + 1, n + 1):
                    if finite:
                        tail_score += gap_penalty
                    else:
                        tail_score += score_fn(observed[e - 1], defined[-1])
                    score_cache[(s, e, p)] = (tail_score, False, 0)

    INF = float("-inf")

    # State: (position, last_p) where last_p is the protocol index used in
    # the preceding segment (None at the start).  O(n x P) states — no
    # exhausted-set tracking needed since protocol reuse is permitted.
    # best_score[(pos, last_p)] = best total score reaching position pos
    best_score: Dict[Tuple[int, Optional[int]], float] = {(0, None): 0.0}
    # back[(pos, last_p)] = (prev_pos, p, prev_last_p)
    back: Dict[Tuple[int, Optional[int]], Tuple[int, int, Optional[int]]] = {}

    # Index reachable last_p values per position to avoid iterating all P
    # states at every position — only visit states that were actually reached.
    reachable: Dict[int, List[Optional[int]]] = {0: [None]}

    for s in range(0, n - min_segment_length + 1):
        if s not in reachable:
            continue
        for last_p in reachable[s]:
            score_so_far = best_score.get((s, last_p), INF)
            if score_so_far == INF:
                continue
            for p in range(P):
                switch = (protocol_switch_penalty
                          if last_p is not None and last_p != p else 0.0)
                for e in range(s + min_segment_length, n + 1):
                    seg_score, reached_end, unused = score_cache[(s, e, p)]
                    # Reward reaching the None sentinel of a finite protocol
                    completion = (protocol_completion_bonus
                                  if proto_finite[p] and reached_end
                                  else 0.0)
                    # Penalise unused protocol positions to prefer shorter
                    # protocols when a shorter one is a subset of a longer one
                    incomplete = incomplete_penalty * unused
                    candidate = score_so_far + seg_score + switch + completion + incomplete
                    key = (e, p)
                    if candidate > best_score.get(key, INF):
                        best_score[key] = candidate
                        back[key] = (s, p, last_p)
                        if e not in reachable:
                            reachable[e] = []
                        if p not in reachable[e]:
                            reachable[e].append(p)

    best_end_key = max(
        ((k, v) for k, v in best_score.items() if k[0] == n),
        key=lambda kv: kv[1],
        default=(None, INF),
    )
    if best_end_key[0] is None:
        raise RuntimeError(
            "Segmentation DP could not cover the full sequence. "
            "Try reducing min_segment_length."
        )

    segments: List[SegmentResult] = []
    key = best_end_key[0]
    while key in back:
        pos, last_p = key
        s, p, prev_last_p = back[key]
        # Compute full AlignResult lazily — only for segments in the optimal path
        ar = align(
            observed[s:pos], proto_list[p],
            score_fn,
            gap_penalty=gap_penalty,
            insertion_penalty=insertion_penalty,
            match=match,
            mismatch=mismatch,
        )
        # align_score includes the completion bonus so it matches what the DP
        # used to select this segment.
        cached_score, reached_end, unused = score_cache[(s, pos, p)]
        completion = (protocol_completion_bonus
                      if proto_finite[p] and reached_end else 0.0)
        incomplete = incomplete_penalty * unused
        segments.append(SegmentResult(
            protocol_name    = proto_names[p],
            start            = s,
            end              = pos,
            align_score      = cached_score + completion + incomplete,
            assigned_cycles  = ar.assigned_cycles,
            assigned_indices = ar.assigned_indices,
            post_termination = ar.post_termination,
        ))
        key = (s, prev_last_p)

    segments.reverse()
    return segments


def _flatten_segments(
    segments: List[SegmentResult],
    df: pd.DataFrame,
    observed_len: int,
) -> pd.DataFrame:
    """Attach segment results back onto the DataFrame as new columns."""
    out = df.copy()
    assigned_protocol = [None] * observed_len
    protocol_cycle    = [None] * observed_len
    protocol_position = [None] * observed_len
    post_termination  = [False] * observed_len
    segment_id_col    = [None] * observed_len
    segment_score_col = [None] * observed_len

    for seg_idx, seg in enumerate(segments):
        for local_i, global_i in enumerate(range(seg.start, seg.end)):
            assigned_protocol[global_i] = seg.protocol_name
            protocol_cycle[global_i]    = seg.assigned_cycles[local_i]
            protocol_position[global_i] = seg.assigned_indices[local_i]
            post_termination[global_i]  = seg.post_termination[local_i]
            segment_id_col[global_i]    = seg_idx
            segment_score_col[global_i] = seg.align_score

    out["assigned_protocol"] = assigned_protocol
    out["protocol_cycle"]    = protocol_cycle
    out["protocol_position"] = protocol_position  # position within the protocol's cycles (None = not aligned)
    out["post_termination"]  = post_termination
    out["segment_id"]        = segment_id_col
    out["segment_score"]     = segment_score_col
    return out




