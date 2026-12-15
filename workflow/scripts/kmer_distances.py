"""k-mer count matrix utilities.

Two modes over a K x N count matrix (rows = k-mers, columns = samples):

1. Distance mode (default): streams the matrix and reports average pairwise
   Bray-Curtis and cosine distances over the sample columns, with optional
   min-hash row subsetting and per-column sum/non-zero outputs.

2. Spectrum mode (--spectrum-out): streams the matrix once and computes
   incidence spectra h(k) (number of k-mers present in exactly k samples)
   at each depth standardization point and count threshold, plus the
   empirical rarefaction curve and neutral-theory (Ewens) comparison
   curve derived from the unthinned spectrum.
"""

import os

# Single-threaded BLAS inside workers; parallelism comes from joblib threads.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import contextlib
import io
import shutil
import subprocess
import zlib

import click
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
import gzip
from pathlib import Path
import random
import mmh3

#CHUNK_ROWS = 100000

def process_chunk(values, col_sums):
    """Partial pairwise sums for one row-chunk of the count matrix.

    Returns (bc_sum, dot, sq): the sum of Bray-Curtis distances over all
    sample pairs, the pairwise dot-product matrix, and per-sample squared
    norms, each restricted to this chunk's rows.
    """
    Y = values.T  # n_samples x n_rows
    with np.errstate(divide="ignore", invalid="ignore"):
        Yn = Y / col_sums[:, None]
    # For L1-normalized columns, Bray-Curtis equals half the L1 distance.
    # Sum of pairwise L1 distances via per-column sort: each sorted value
    # s_k contributes (2k - n + 1) * s_k.
    n = Yn.shape[0]
    k = np.arange(n)
    bc = (np.sort(Yn, axis=0) * (2 * k - n + 1)[:, None]).sum() / 2
    dot = Y @ Y.T
    sq = (Y * Y).sum(axis=1)
    return bc, dot, sq


import heapq

def add_heap(heap, hash_value, index_value, n):
    """
    Maintain a max-heap of size n containing the n smallest packed keys seen.

    Key packing: (hash << 32) | row_index, so heap order breaks hash ties by
    row order and each entry knows which row it came from. Stored negated to
    emulate a max-heap with heapq (a min-heap).
    """
    key = (hash_value << 32) | index_value
    if len(heap) < n:
        heapq.heappush(heap, -key)
    elif key < -heap[0]:  # -heap[0] is the current max packed key
        heapq.heapreplace(heap, -key)
    return heap

@contextlib.contextmanager
def open_binary(path, threads=1):
    """Yield a binary reader for path, transparently handling gzip.

    Gzipped input is decompressed by a ``pigz`` subprocess when ``threads > 1``
    and pigz is available, otherwise by the single-threaded gzip module. The
    subprocess is always reaped, including when the consumer stops early.
    """
    if Path(path).suffix.lower() == ".gz":
        if threads > 1 and shutil.which("pigz"):
            proc = subprocess.Popen(
                ["pigz", "-dc", "-p", str(threads), path],
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
                bufsize=1 << 20,
            )
            try:
                yield proc.stdout
            finally:
                try:
                    proc.stdout.close()
                except OSError:
                    pass
                if proc.poll() is None:
                    proc.terminate()
                proc.wait()
            return
        with gzip.open(path, "rb") as handle:
            yield handle
        return
    with open(path, "rb") as handle:
        yield handle


@contextlib.contextmanager
def open_text(path, threads=1):
    """Yield a text-line iterator for path, transparently handling gzip."""
    with open_binary(path, threads=threads) as src:
        yield io.TextIOWrapper(src, encoding="utf-8")


M_GRID = (1, 2, 5, 10, 25, 50, 100, 150, 200)


def count_lines(path, threads=1):
    """Number of rows in a text or gzip table file."""
    n = 0
    with open_text(path, threads=threads) as x:
        for _ in x:
            n += 1
    return n


def parse_grid(text, cast):
    """Parse a comma-separated CLI grid like '0,0.5,1'."""
    values = [cast(v) for v in str(text).split(",") if v.strip()]
    if not values:
        raise ValueError(f"empty grid: {text!r}")
    return values


def fmt_num(x):
    """Filename-safe label for a numeric grid value (0 not 0.0)."""
    xi = int(x)
    return str(xi) if x == xi else str(x)


def fit_power_law(ms, us):
    """Least-squares log-log fit u = c*m^z; returns (z, r2)."""
    if len(ms) < 2 or any(u <= 0 for u in us):
        return float("nan"), float("nan")
    lm = np.log(np.asarray(ms, dtype=float))
    lu = np.log(np.asarray(us, dtype=float))
    if lu.var() == 0:
        return float("nan"), float("nan")
    z, logc = np.polyfit(lm, lu, 1)
    resid = lu - (z * lm + logc)
    return float(z), float(1 - resid.var() / lu.var())


def rarefy_disjointprob(N, m_grid, h):
    """Sampling-based rarefaction of an incidence histogram.

    h: array of length N+1, h[k] = number of k-mers present in exactly k
    samples. Returns a list of (m, U(m)) where
    U(m) = sum_k h[k] * (1 - C(N-m, k)/C(N, k)) is the expected number of
    distinct k-mers present in a uniformly random subset of m samples
    (Heck et al. 1975 sample-based rarefaction).
    """
    ks = np.arange(1, N + 1, dtype=float)
    hv = h[1:].astype(float)
    points = []
    seen = set()
    for m in m_grid:
        m = int(min(m, N))
        if m in seen:
            continue
        seen.add(m)
        valid = ks <= (N - m)
        # P(disjoint) = prod_{t=0}^{m-1} (N-k-t)/(N-t), stable log form;
        # k > N-m is impossible to miss, so those terms are exactly 1.
        logp = np.zeros(len(ks))
        with np.errstate(divide="ignore"):
            for t in range(m):
                logp[valid] += np.log((N - ks[valid] - t) / (N - t))
        Pd = np.exp(logp)
        Pd[~valid] = 0.0
        points.append((m, float((hv * (1.0 - Pd)).sum())))
    if len(seen) == 0 or max(int(min(m, N)) for m in m_grid) < N:
        # endpoint: the full union (u(N) is the primary cross-species scalar)
        points.append((N, float(hv.sum())))
    return points


def ewens_theta_from_total(N, k_total):
    """Neutral infinite-sites theta hat matching the observed union size.

    Under Ewens with theta, the expected number of segregating sites in a
    sample of N is theta * H_N, so theta_hat = k_total / H_N.
    """
    H = sum(1.0 / i for i in range(1, N + 1))
    return k_total / H


def spectrum_init(N, depth_grid, count_grid, base_count=1):
    """Allocate one zeroed incidence histogram per (depth, count-threshold).

    ``hists[d]`` is the base spectrum: k-mers reaching at least ``base_count``
    counts (the definition of "present"). ``hists[(d, c)]`` is the spectrum at
    the extra threshold ``c``; thresholds equal to ``base_count`` are not
    duplicated. All histograms have N+1 bins so that index k is the k-th bin.
    """
    ks_max = N + 1
    hists = {}
    for d in depth_grid:
        key = fmt_num(d)
        hists[key] = np.zeros(ks_max, dtype=np.int64)
        for c in count_grid:
            if c == base_count:
                continue
            hists[(key, c)] = np.zeros(ks_max, dtype=np.int64)
    return hists


def spectrum_accumulate(vals, depth, genome_size, depth_grid, count_grid, rng, hists,
                        base_count=1):
    """Add one chunk of count cells to the incidence histograms in place.

    ``hists`` is mutated; the return value is the number of rows in this chunk
    that are present (at ``base_count``) in no sample before thinning (the h0
    count). Columns whose thinning probability is already 1 are copied rather
    than drawn from, so the binomial (and the RNG stream) is only consumed
    where thinning can change a count.
    """
    ks_max = next(iter(hists.values())).size
    thinned = {}
    for d in sorted(depth_grid):
        if d == 0:
            continue
        p = np.clip(d * genome_size / depth, 0.0, 1.0)
        if np.all(p >= 1.0):
            thinned[d] = vals.astype(np.int64)
            continue
        out = np.empty(vals.shape, dtype=np.int64)
        saturated = p >= 1.0
        out[:, saturated] = vals[:, saturated].astype(np.int64)
        drawing = ~saturated
        if drawing.any():
            out[:, drawing] = rng.binomial(
                vals[:, drawing].astype(np.int64), p[drawing][None, :]
            )
        thinned[d] = out

    h0 = 0
    for d in depth_grid:
        base = vals if d == 0 else thinned[d]
        key = fmt_num(d)
        k = (base >= base_count).sum(axis=1)
        if d == 0:
            h0 += int((k == 0).sum())
        hists[key] += np.bincount(k, minlength=ks_max)[:ks_max]
        for c in count_grid:
            if c == base_count:
                continue
            kc = (base >= c).sum(axis=1)
            hists[(key, c)] += np.bincount(kc, minlength=ks_max)[:ks_max]
    return h0


def spectrum_finalize(spectrum_out, hists, N, rows_seen, h0, depth, genome_size,
                      depth_grid, count_grid, seed, chunk_size, union_rows,
                      base_count=1):
    """Write incidence spectra, rarefaction/Ewens curves and the summary info."""
    ks_max = N + 1
    if fmt_num(0.0) not in hists:
        raise ValueError("depth grid must include 0 (the unthinned spectrum).")

    for d in depth_grid:
        key = fmt_num(d)
        out_path = spectrum_out + "_incidence_d" + key + ".txt"
        with open(out_path, "w") as dst:
            for k in range(1, ks_max):
                dst.write(f"{k},{hists[key][k]}\n")
        print(f"Wrote incidence spectrum to {out_path}")
        for c in count_grid:
            if c == base_count:
                continue
            out_path = spectrum_out + "_incidence_d" + key + "_c" + str(c) + ".txt"
            with open(out_path, "w") as dst:
                for k in range(1, ks_max):
                    dst.write(f"{k},{hists[(key, c)][k]}\n")
            print(f"Wrote c-thresholded incidence spectrum to {out_path}")

    k_total = int(hists[fmt_num(0.0)][1:].sum())
    if k_total == 0:
        raise ValueError("No k-mer is present in any sample; check the input table.")

    # rarefaction (empirical) + neutral Ewens comparison from the unthinned
    # presence spectrum
    U_points = rarefy_disjointprob(N, M_GRID, hists[fmt_num(0.0)])
    U1 = U_points[0][1]
    if U1 <= 0:
        raise ValueError("U(1) is zero; all sample columns are empty?")
    u_emp = [(m, U / U1) for m, U in U_points]
    z_emp, r2_emp = fit_power_law([m for m, _ in u_emp if m >= 2], [u for m, u in u_emp if m >= 2])

    theta = ewens_theta_from_total(N, k_total)
    theo_h = np.zeros(ks_max, dtype=np.float64)
    for i in range(1, N + 1):
        theo_h[i] = theta / i
    theo_points = rarefy_disjointprob(N, M_GRID, theo_h)
    theo1 = theo_points[0][1]
    u_theo = [(m, U / theo1) for m, U in theo_points]
    z_theo, r2_theo = fit_power_law([m for m, _ in u_theo if m >= 2], [u for m, u in u_theo if m >= 2])

    rare_path = spectrum_out + "_rarefaction.txt"
    with open(rare_path, "w") as dst:
        for (m, ue), (_, ut) in zip(u_emp, u_theo):
            dst.write(f"{m},{ue},{ut}\n")
    print(f"Wrote rarefaction and Ewens comparison curves to {rare_path}")

    info_path = spectrum_out + "_spectrum_info.txt"
    with open(info_path, "w") as dst:
        dst.write(f"N {N}\n")
        dst.write(f"table_rows {rows_seen}\n")
        dst.write("union_rows " + str(rows_seen if union_rows is None else union_rows) + "\n")
        dst.write(f"genome_size {genome_size}\n")
        dst.write("k_total " + str(k_total) + "\n")
        dst.write("h0_frac " + str(h0 / float(rows_seen)) + "\n")
        dst.write("depth_grid " + ",".join(fmt_num(d) for d in depth_grid) + "\n")
        dst.write("count_grid " + ",".join(str(c) for c in count_grid) + "\n")
        dst.write("base_count " + str(base_count) + "\n")
        dst.write("seed " + str(seed) + "\n")
        dst.write("theta " + str(theta) + "\n")
        dst.write("z_empirical " + str(z_emp) + "\n")
        dst.write("z_empirical_r2 " + str(r2_emp) + "\n")
        dst.write("u_empirical_last " + str(u_emp[-1][1]) + "\n")
        dst.write("u_empirical_last_m " + str(u_emp[-1][0]) + "\n")
        dst.write("z_theoretical " + str(z_theo) + "\n")
        dst.write("z_theoretical_r2 " + str(r2_theo) + "\n")
        dst.write("chunk_size " + str(chunk_size) + "\n")
        dst.write("per_sample_depth " + ",".join(repr(float(v)) for v in depth) + "\n")
    print(f"Wrote spectrum summary to {info_path}")


def _count_rows_in_prefix(path, nbytes):
    """Count complete lines in the first ``nbytes`` of compressed (or plain) input.

    Used to estimate how many rows a compressed table holds without
    decompressing all of it: count rows per compressed byte on a prefix, then
    extrapolate to the file size.
    """
    lines = 0
    if Path(path).suffix.lower() == ".gz":
        decompressor = zlib.decompressobj(16 + zlib.MAX_WBITS)
        with open(path, "rb") as handle:
            remaining = nbytes
            while remaining > 0:
                chunk = handle.read(min(1 << 22, remaining))
                if not chunk:
                    break
                remaining -= len(chunk)
                lines += decompressor.decompress(chunk).count(b"\n")
    else:
        with open(path, "rb") as handle:
            lines = handle.read(nbytes).count(b"\n")
    return lines


def make_subset_table_file(input, out_table, out_info, target, seed, seperator,
                           threads=1, calibrate_bytes=1 << 30):
    """Write a random subset of a k-mer table in a single pass.

    Rows are kept when the hash of their k-mer falls below a threshold chosen so
    that the expected number of kept rows equals ``target``. The threshold is
    derived from a rows-per-compressed-byte estimate measured on the first
    ``calibrate_bytes``, so the file is decompressed once instead of the two
    passes a bottom-k sketch needs.

    Output layout matches the historical subset tables: the k-mer column is
    dropped and tabs become spaces.
    """
    total_bytes = os.path.getsize(input)
    calib_bytes = max(1, min(calibrate_bytes, total_bytes))
    calib_rows = _count_rows_in_prefix(input, calib_bytes)
    if calib_rows <= 0:
        raise ValueError(f"Could not count any rows in the first {calib_bytes} bytes of {input}.")

    rows_per_byte = calib_rows / calib_bytes
    rows_est = max(int(rows_per_byte * total_bytes), calib_rows)
    if rows_est <= target:
        threshold = 1 << 32
        print(f"Estimated {rows_est} rows <= target {target}; keeping every row.")
    else:
        threshold = max(1, int((1 << 32) * target / rows_est))
        print(f"Estimated {rows_est} rows; hash threshold {threshold} for target {target}.")

    total_rows = 0
    kept = 0
    tmp_path = out_table + ".tmp"
    with open_text(input, threads=threads) as src, open(tmp_path, "w") as dst:
        for line in src:
            total_rows += 1
            kmer, sep, rest = line.partition(seperator)
            if not sep:
                raise ValueError(
                    f"Row {total_rows} of {input} has no {seperator!r} separator; "
                    "check --seperator."
                )
            if mmh3.hash(kmer, seed, signed=False) < threshold:
                dst.write(rest.rstrip("\n").replace(seperator, " ") + "\n")
                kept += 1
    os.replace(tmp_path, out_table)

    with open(out_info, "w") as dst:
        dst.write("sampler hash-threshold\n")
        dst.write(f"seed {seed}\n")
        dst.write(f"threshold {threshold}\n")
        dst.write(f"target {target}\n")
        dst.write(f"rows_est {rows_est}\n")
        dst.write(f"rows_total {total_rows}\n")
        dst.write(f"rows_kept {kept}\n")
        dst.write(f"compressed_bytes {total_bytes}\n")
        dst.write(f"calibrate_bytes {calib_bytes}\n")
    print(f"Wrote {kept} of {total_rows} rows to {out_table} and provenance to {out_info}")


def iter_polars_chunks(path, seperator, chunk_size, usecols, ncols, threads=1,
                       block_bytes=64 << 20):
    """Yield float64 count arrays parsed by polars, ``chunk_size`` rows at a time.

    The table is read as blocks of decompressed bytes, each cut at the last
    newline and parsed independently, so memory stays bounded and the returned
    chunks have exactly ``chunk_size`` rows (the last one may be shorter). That
    keeps the chunk grid - and therefore the seeded thinning streams used by the
    spectrum - identical to the pandas reader's.

    The full column set is declared to polars (kept columns as integers, the
    rest - typically the k-mer string - as strings) because its CSV reader
    rejects a schema that does not cover every column; the kept columns are
    selected after parsing.
    """
    import polars as pl

    usecols = list(usecols)
    kept = set(usecols)
    kept_names = [f"column_{i}" for i in usecols]
    schema = {
        f"column_{i}": (pl.Int64 if i in kept else pl.Utf8) for i in range(ncols)
    }

    def parse(body):
        frame = pl.read_csv(io.BytesIO(body), separator=seperator,
                            has_header=False, schema=schema)
        return frame.select(kept_names)

    pending = None
    with open_binary(path, threads=threads) as src:
        remainder = b""
        while True:
            block = src.read(block_bytes)
            if not block:
                if remainder:
                    try:
                        frame = parse(remainder)
                    except Exception:
                        # A truncated final line (an input cut mid-row) has too
                        # few fields; drop it rather than fail the whole read.
                        print("warning: dropping an incomplete final row")
                    else:
                        pending = frame if pending is None else pl.concat([pending, frame])
                    remainder = b""
                break
            data = remainder + block
            cut = data.rfind(b"\n")
            if cut < 0:
                remainder = data
                continue
            body, remainder = data[:cut + 1], data[cut + 1:]
            frame = parse(body)
            pending = frame if pending is None else pl.concat([pending, frame])
            while pending.height >= chunk_size:
                yield pending.slice(0, chunk_size).to_numpy().astype(np.float64, copy=False)
                pending = pending.slice(chunk_size)
    if pending is not None and pending.height > 0:
        yield pending.to_numpy().astype(np.float64, copy=False)


def iter_table_chunks(path, reader, seperator, chunk_size, usecols, ncols, threads=1):
    """Yield 2-D float64 count chunks of a k-mer table with the chosen reader."""
    if reader == "polars":
        yield from iter_polars_chunks(path, seperator, chunk_size, usecols, ncols,
                                      threads=threads)
        return
    for chunk in pd.read_csv(path, sep=seperator, header=None, chunksize=chunk_size,
                             dtype=np.float64, usecols=list(usecols)):
        yield chunk.values


def batched(iterable, size):
    """Yield lists of at most ``size`` items from an iterator.

    Used to bound peak memory when parallel results are aggregated: joblib
    collects every task's return value, so feeding it the whole table would
    hold one samples x samples matrix per chunk at once.
    """
    batch = []
    for item in iterable:
        batch.append(item)
        if len(batch) >= size:
            yield batch
            batch = []
    if batch:
        yield batch


def process_chunk_with_spectrum(values, col_sums, depth, genome_size, depth_grid,
                                count_grid, seed, chunk_index, base_count=1):
    """Distance partials plus this chunk's incidence histograms.

    The spectrum is accumulated from the same cells the distance pass reads, so
    no second pass over the table is needed. Each chunk draws from its own
    seeded RNG stream (seed + chunk index) to stay deterministic regardless of
    thread scheduling.
    """
    rng = np.random.default_rng(seed + chunk_index)
    hists = spectrum_init(len(col_sums), depth_grid, count_grid, base_count=base_count)
    h0 = spectrum_accumulate(values, depth, genome_size, depth_grid, count_grid,
                             rng, hists, base_count=base_count)
    bc, dot, sq = process_chunk(values, col_sums)
    return bc, dot, sq, hists, h0, values.shape[0]


def run_spectrum(input, spectrum_out, depth_totals, genome_size, depth_grid,
                 count_grid, seed, subset_rows_count, union_rows, chunk_size,
                 print_freq, seperator=" ", base_count=1, threads=1, reader="pandas"):
    """Spectrum mode: incidence spectra with depth standardization and count
    thresholds, plus rarefaction and Ewens comparison curves.

    Per-sample depth is estimated from the per-sample k-mer counts in
    depth_totals (computed over this same table), scaled by the ratio of
    union-table rows to subset-table rows; the thinning probability for a
    target depth d (in units of genome_size) is p_j = min(1, d*G/D_j).

    When the input is the full k-mer table, pass neither ``subset_rows_count``
    nor ``union_rows``: the sums are then already full-table sums, so no scaling
    is applied and the table is never pre-counted (the row count is taken from
    the streaming pass instead).
    """
    print("Spectrum mode: computing k-mer incidence spectra...")

    if depth_totals is None:
        raise click.ClickException("--spectrum-out requires --depth-totals (per-sample sums from a distance run over the same table).")

    full_table = subset_rows_count is None and union_rows is None
    if full_table:
        # The table is the full k-mer table, so depth_totals are already
        # full-table sums: no scaling, and no extra pass to count rows.
        rows_subset = None
        union = None
        print("Full-table mode: using depth totals as-is (no subset scaling).")
    else:
        rows_subset = subset_rows_count if subset_rows_count is not None else count_lines(input, threads=threads)
        union = union_rows if union_rows is not None else rows_subset
        print(f"Subset table rows: {rows_subset}; union rows: {union}")

    col_sums = np.array([float(v) for v in open(depth_totals).read().strip().split(",")])
    depth = col_sums if full_table else col_sums * (union / float(rows_subset))

    # sanity + layout: match the sums length against the table's column count
    # to auto-detect whether column 0 is a k-mer string column (paste tables)
    # or a sample column (subset tables, which have the k-mer column stripped)
    with open_text(input, threads=threads) as x:
        header_cols = len(x.readline().rstrip("\n").split(seperator))
    N = len(col_sums)
    if N == header_cols - 1:
        first_sample_col = 1
        print("First column looks like a k-mer string column; excluding it.")
    elif N == header_cols:
        first_sample_col = 0
        print("Table has no k-mer column (counts only); all columns are samples.")
    else:
        raise ValueError(
            f"depth_totals has {N} columns but the table has {header_cols} columns; "
            "the sums must come from a distance run over this same table."
        )
    if N < 2:
        raise ValueError(f"Spectrum mode needs at least 2 sample columns; found {N}.")

    print(f"Samples: {N}; genome size: {genome_size}")
    print(f"Per-sample depth estimates (in k-mer counts): min {depth.min():.3g}, max {depth.max():.3g}")
    print(f"Depth grid (in G-units): {depth_grid}; count grid: {count_grid}")
    if 0.0 not in depth_grid:
        raise click.ClickException("--depth-grid must include 0 (the unthinned spectrum, which rarefaction and the Ewens comparison are computed from).")

    # one histogram per (depth, count-threshold) pair; hists[d] is the base
    # spectrum at base_count (default: plain presence), written to its own file
    hists = spectrum_init(N, depth_grid, count_grid, base_count=base_count)

    rng = np.random.default_rng(seed)
    chunk_tracker = 0
    chunks = iter_table_chunks(input, reader, seperator, chunk_size,
                               range(first_sample_col, first_sample_col + N),
                               header_cols, threads=threads)
    h0_total = 0
    rows_seen = 0
    for chunk in chunks:
        vals = np.nan_to_num(chunk, nan=0.0)
        h0_total += spectrum_accumulate(vals, depth, genome_size, depth_grid,
                                       count_grid, rng, hists, base_count=base_count)
        rows_seen += vals.shape[0]
        chunk_tracker += 1
        if chunk_tracker % print_freq == 0:
            print(f"{rows_seen} rows processed.")

    if rows_seen == 0:
        raise ValueError(f"Input file {input} is empty")

    spectrum_finalize(spectrum_out, hists, N, rows_seen, h0_total, depth,
                      genome_size, depth_grid, count_grid, seed, chunk_size,
                      None if full_table else union, base_count=base_count)
    print("Done!")

@click.command(context_settings={"show_default": True})
@click.option("-i", "--input", required=True, help="Path to k-mer count matrix")
@click.option("-p", "--prefix", required=True, help="Path to prefix file")
@click.option("-t", "--threads", default=1, help="Number of threads")
@click.option("-c", "--chunk-size", default=100000, help="Number of rows per chunk (lower means less memory is required)")
@click.option("-v", "--print-freq", default=100, help="Print a message every v chunks to indicate progress.")
@click.option("--ignore-first/--no-ignore-first", default=True, help="Toggle whether to ignore first column of text file (e.g. k-mer sequence column). Has no effect when --subset-rows is set, since subset mode always hashes and excludes the first column.")
@click.option("--subset-columns", type=click.IntRange(min=2), default=None, help="Randomly subset to this many columns before calculating distances. Must be an integer.")
@click.option("--subset-rows", type=click.IntRange(min=2), default=None, help="Randomly subset to this many rows by bottom-k min-hash of the first column (k-mer string) before calculating distances. The k-mer column is always excluded from the distance matrix in this mode. Requires --no-ignore-first. Writes the kept rows to {prefix}_subset_rows.txt.")
@click.option("--seed", default=1, help="Seed for the min-hash function used by --subset-rows and for the binomial thinning draws in spectrum mode.")
@click.option("--spectrum-out", type=click.Path(), default=None, help="Enable spectrum mode: compute incidence spectra h(k) (k-mers present in exactly k samples) at each depth standardization point and count threshold, plus rarefaction and Ewens comparison curves; PREFIX for the outputs ({prefix}_incidence_d{d}.txt, {prefix}_rarefaction.txt, {prefix}_spectrum_info.txt). Requires --depth-totals. Distance outputs are not produced in this mode. Works on both tables with a k-mer string first column (excluded) and counts-only subset tables (auto-detected against the --depth-totals length).")
@click.option("--depth-totals", type=click.Path(exists=True), default=None, help="Per-sample summed k-mer counts as a comma-separated line, from a distance-mode run (--no-ignore-first) over the same table ({prefix}_sums.txt). Used to estimate per-sample depth for depth standardization.")
@click.option("--genome-size", type=float, default=None, help="Genome size G (assembly bp); depth standardization d is expressed in units of G.")
@click.option("--depth-grid", default=None, help="Comma-separated depth standardization points in G-units (default: 0,0.5,1,2,5,10).")
@click.option("--count-grid", default=None, help="Comma-separated count thresholds c for the c-thresholded incidence spectra (default: 1,2,5,10,30,100).")
@click.option("--base-count", type=click.IntRange(min=1), default=1, help="Count threshold that defines a k-mer as present for the base spectrum (the one used for k_total, rarefaction and the Ewens comparison). 1 means any count above zero; 5 means at least five observations in a sample. Also suppress the duplicate c-thresholded spectrum at this value.")
@click.option("--subset-rows-count", type=int, default=None, help="Rows in the input table (skips the row-counting pass).")
@click.option("--union-rows", type=int, default=None, help="Rows in the full union table the subset was drawn from; scales per-sample depth estimates. Defaults to the subset row count.")
@click.option("--spectrum-with-distances", is_flag=True, default=False, help="Accumulate the incidence spectra during the distance pass instead of running a separate pass. Distances and spectra are then written from one read of the table. Requires the full table (not --subset-rows), --spectrum-out and --genome-size.")
@click.option("--make-subset-table", type=click.Path(), default=None, help="Write a one-pass hash-threshold subset of the table to this path and exit. The k-mer column is dropped and tabs become spaces, matching the historical subset tables.")
@click.option("--subset-target", type=click.IntRange(min=1), default=10000000, help="Number of rows wanted by --make-subset-table (expected, not exact).")
@click.option("--subset-info", type=click.Path(), default=None, help="Provenance file for --make-subset-table (default: the table path with _subset_info.txt).")
@click.option("--calibrate-bytes", type=click.IntRange(min=1), default=1 << 30, help="Compressed bytes used to estimate rows per byte for --make-subset-table.")
@click.option("--reader", "reader_kind", type=click.Choice(["pandas", "polars"]), default="pandas", help="Chunked parser for the count matrix. 'pandas' is the default and the recommended choice for essentially all tables. 'polars' is EXPERIMENTAL: it parses decompressed blocks with the polars package and only pays off on very wide tables (measured ~13%% faster at 1,190 columns, and slower on narrow ones), so use it only when benchmarking a wide table justifies it.")
@click.option("-s", "--seperator", default=" ", help="Separator between columns")


def main(input, prefix, threads, chunk_size, print_freq, ignore_first, subset_columns, subset_rows, seed, spectrum_out, depth_totals, genome_size, depth_grid, count_grid, subset_rows_count, union_rows, seperator, spectrum_with_distances, base_count, make_subset_table, subset_target, subset_info, calibrate_bytes, reader_kind):
    """Average Bray-Curtis and cosine distances over all column pairs, or k-mer incidence spectra if --spectrum-out is set."""
    # Interpret escape sequences like '\t' (single quotes in bash pass the
    # literal two characters backslash+t) so both --seperator '\t' and
    # --seperator $'\t' work.
    seperator = seperator.encode().decode("unicode_escape")

    if make_subset_table is not None:
        info_path = subset_info or (os.path.splitext(make_subset_table)[0] + "_subset_info.txt")
        make_subset_table_file(
            input=input,
            out_table=make_subset_table,
            out_info=info_path,
            target=subset_target,
            seed=seed,
            seperator=seperator,
            threads=threads,
            calibrate_bytes=calibrate_bytes,
        )
        return

    spec_depth_grid = parse_grid(depth_grid, float) if depth_grid is not None else [0.0, 0.5, 1.0, 2.0, 5.0, 10.0]
    spec_count_grid = parse_grid(count_grid, int) if count_grid is not None else [1, 2, 5, 10, 30, 100]

    if spectrum_with_distances:
        if spectrum_out is None:
            raise click.ClickException("--spectrum-with-distances requires --spectrum-out.")
        if genome_size is None:
            raise click.ClickException("--spectrum-with-distances requires --genome-size.")
        if subset_rows is not None:
            raise click.ClickException(
                "--spectrum-with-distances requires the full table; it cannot be "
                "combined with --subset-rows (depth totals would not match)."
            )
        if 0.0 not in spec_depth_grid:
            raise click.ClickException("--depth-grid must include 0 (the unthinned spectrum).")

    if spectrum_out is not None and not spectrum_with_distances:
        run_spectrum(
            input=input,
            spectrum_out=spectrum_out,
            depth_totals=depth_totals,
            genome_size=genome_size,
            depth_grid=spec_depth_grid,
            count_grid=spec_count_grid,
            seed=seed,
            subset_rows_count=subset_rows_count,
            union_rows=union_rows,
            chunk_size=chunk_size,
            print_freq=print_freq,
            seperator=seperator,
            base_count=base_count,
            threads=threads,
            reader=reader_kind,
        )
        return

    print("Determining number of columns in k-mer table...")

    if Path(input).suffix.lower() == ".gz":
        print("Detected .gz at end of file name. Assuming file is gzip compressed...")
        with gzip.open(input, 'rt') as x:
            ncols = len(x.readline().split(seperator))
    else:
        print("No .gz detected at end of file name. Assuming file is not gzip compressed...")
        with open(input, 'rt') as x:
            ncols = len(x.readline().split(seperator))

    if ncols < 2:
        raise ValueError(
            f"Detected {ncols} column(s) in {input} using separator "
            f"{seperator!r}. Check that the separator matches the file "
            f"(e.g. pass --seperator $'\\t' for tab-separated files)."
        )

    print(f"Number of columns is: {ncols}")

    if subset_rows is not None:
        # Subset-rows mode always hashes and excludes column 0 (the k-mer
        # string) from the distance matrix.
        print("Subset-rows mode: excluding first column (k-mer strings) from distance matrix...")
        cols_kept=range(1,ncols)
    elif ignore_first:
        print("Ignoring first column...")
        cols_kept=range(1,ncols)
    else:
        print("Not ignoring first column...")
        cols_kept=range(0,ncols)

    if subset_columns is None:
        print("Not subsetting columns...")
    else:
        print(f"Subsetting to {subset_columns} columns...")
        cols_kept = random.sample(cols_kept, subset_columns)
        print(f"Kept columns are: {cols_kept}")

    # Min-hash k-mer subsetting if needed
    print("Loading k-mer count matrix by chunk...")
    if subset_rows is None:
        print("Not subsetting rows by min-hash...")
        chunks = iter_table_chunks(input, reader_kind, seperator, chunk_size, cols_kept, ncols, threads=threads)
    elif ignore_first:
        raise click.ClickException(
            "If --subset-rows is set, then --no-ignore-first should also be set, "
            "because the first column needs to be a k-mer string to min-hash."
        )
    else:
        print(f"Pass 0: bottom-k min-hash subsetting to {subset_rows} rows (seed={seed})...")

        # Single pass over the raw lines: hash the k-mer (first field only,
        # split() avoids hashing the rest of the line), keep the n smallest
        # hashes in a bounded max-heap of packed keys.
        heap = []
        index_value = 0
        with open_text(input, threads=threads) as x:
            for line in x:
                kmer = line.split(seperator, 1)[0]
                hash_value = mmh3.hash(kmer, seed, signed=False)
                add_heap(heap, hash_value, index_value, subset_rows)
                index_value += 1

        total_rows = index_value
        rows_kept = sorted(-k & 0xFFFFFFFF for k in heap)
        print(f"Hashed {total_rows} rows; kept {len(rows_kept)} rows.")
        if len(rows_kept) < subset_rows:
            raise ValueError(
                f"Input file {input} has {total_rows} rows, fewer than "
                f"--subset-rows {subset_rows}."
            )

        # Second linear scan: write the kept rows, in original file order,
        # byte-for-byte, to {prefix}_subset_rows.txt. This file is both the
        # provenance record and the input for passes 1 and 2.
        subset_path = prefix + "_subset_rows.txt"
        print(f"Writing min-hash subset rows to {subset_path}...")
        with open_text(input, threads=threads) as src, open(subset_path, "w") as dst:
            keep_iter = iter(rows_kept)
            next_keep = next(keep_iter, None)
            for index_value, line in enumerate(src):
                if index_value == next_keep:
                    dst.write(line)
                    next_keep = next(keep_iter, None)
                    if next_keep is None:
                        break

        print("Loading k-mer count matrix from subset file by chunk...")
        # Subset file has the same columns as the input; column 0 was already
        # dropped from cols_kept above, --subset-columns already applied.
        chunks = iter_table_chunks(subset_path, reader_kind, seperator, chunk_size, cols_kept, ncols, threads=threads)
    #print("Loading k-mer count matrix by chunk...")
    #reader = pd.read_csv(input, sep=seperator, header=None, chunksize=chunk_size, dtype=np.float64, usecols=cols_kept)

    print("Pass 1: column sums...")
    col_sums = None
    col_non_zero = None
    chunk_tracker = 0

    for chunk in chunks:
        s = chunk.sum(axis=0)
        b = (chunk > 0).sum(axis=0)
        col_sums = s if col_sums is None else col_sums + s
        col_non_zero = b if col_non_zero is None else col_non_zero + b

        chunk_tracker += 1
        if chunk_tracker % print_freq == 0:
            print(f"{chunk_tracker*chunk_size} rows processed.")

    if col_sums is None:
        raise ValueError(f"Input file {input} is empty")

    print(f"Write summed k-mer counts per column to {prefix}" + "_sums.txt" + "...")
    with open(prefix + "_sums.txt", "w") as file:
        file.write(",".join(map(str, col_sums)))

    print(f"Write total unique k-mers per column to {prefix}" + "_non_zero.txt" + "...")
    with open(prefix + "_non_zero.txt", "w") as file:
        file.write(",".join(map(str, col_non_zero)))

    n = len(col_sums)
    num_pairs = n * (n - 1) // 2
    print(f"Number of columns: {n}")
    print(f"Number of column pairs: {num_pairs}")

    print("Pass 2: pairwise distances...")
    if subset_rows is None:
        chunks = iter_table_chunks(input, reader_kind, seperator, chunk_size, cols_kept, ncols, threads=threads)
    else:
        # Read the same subset rows as pass 1 so both passes are consistent.
        chunks = iter_table_chunks(subset_path, reader_kind, seperator, chunk_size, cols_kept, ncols, threads=threads)

    accumulate_spectrum = spectrum_out is not None and spectrum_with_distances
    if accumulate_spectrum:
        print("Also accumulating k-mer incidence spectra from the same pass...")
        # The full table is used as-is: col_sums are already full-table sums, so
        # no subset scaling is applied to the per-sample depth estimates.
        depth = col_sums
        hists_total = spectrum_init(n, spec_depth_grid, spec_count_grid,
                                    base_count=base_count)
        h0_total = 0
        spectrum_rows = 0

    bc_total = 0.0
    dot_total = None
    sq_total = None
    chunk_index = 0
    # Aggregate in batches so only a bounded number of per-chunk sample x
    # sample matrices are held in memory at a time.
    batch_size = max(threads * 4, 1)
    for batch in batched(chunks, batch_size):
        if accumulate_spectrum:
            chunk_results = Parallel(n_jobs=threads, prefer="threads", pre_dispatch=threads)(
                delayed(process_chunk_with_spectrum)(
                    chunk, col_sums, depth, genome_size,
                    spec_depth_grid, spec_count_grid, seed, chunk_index + i,
                    base_count
                )
                for i, chunk in enumerate(batch)
            )
            for bc, dot, sq, chunk_hists, chunk_h0, chunk_rows in chunk_results:
                bc_total += bc
                dot_total = dot if dot_total is None else dot_total + dot
                sq_total = sq if sq_total is None else sq_total + sq
                for key in hists_total:
                    hists_total[key] += chunk_hists[key]
                h0_total += chunk_h0
                spectrum_rows += chunk_rows
        else:
            chunk_results = Parallel(n_jobs=threads, prefer="threads", pre_dispatch=threads)(
                delayed(process_chunk)(chunk, col_sums) for chunk in batch
            )
            for bc, dot, sq in chunk_results:
                bc_total += bc
                dot_total = dot if dot_total is None else dot_total + dot
                sq_total = sq if sq_total is None else sq_total + sq
        chunk_index += len(batch)

    if accumulate_spectrum:
        spectrum_finalize(spectrum_out, hists_total, n, spectrum_rows, h0_total,
                          depth, genome_size, spec_depth_grid, spec_count_grid,
                          seed, chunk_size, None, base_count=base_count)

    norms = np.sqrt(sq_total)
    with np.errstate(divide="ignore", invalid="ignore"):
        cos_matrix = 1 - dot_total / np.outer(norms, norms)
    zero = norms == 0
    cos_matrix[zero, :] = 1.0
    cos_matrix[:, zero] = 1.0
    cos_total = (cos_matrix.sum() - np.trace(cos_matrix)) / 2

    final_result = [str(bc_total / num_pairs), str(cos_total / num_pairs)]

    print(f"Write k-mer distances to {prefix}" + "_dist.txt" + "...")
    with open(prefix + "_dist.txt", "w") as file:
        file.write(",".join(final_result))

    print("Done!")


if __name__ == "__main__":
    main()
