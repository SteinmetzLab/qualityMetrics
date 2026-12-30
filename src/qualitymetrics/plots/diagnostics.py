"""Diagnostics: figures for working out why a number came out the way it did.

Two here. A wideband version of the depth-power map, which shows the noise the
300 Hz version cuts off. And a per-unit view of the noise cutoff metric, drawn
after the one in IBL's data portal
(int-brain-lab/website, plots/static_plots.py, DataLoader.plot_noise_cutoff)
with the intermediate quantities of the calculation added, because on our data
the metric returns values in the thousands and the point is to see why.
"""
from __future__ import annotations

import numpy as np

from ..metrics import MAX_OVER_MEDIAN, noise_cutoff_parts
from ..style import DEPTH_LABEL, TIME_LABEL, despine, use_lab_style

#: The metric's own constants, repeated here so the drawing and the calculation
#: cannot drift apart. They match qualitymetrics.metrics.
PERCENT_THRESHOLD = 0.10
NC_THRESHOLD = 5.0


def depth_power_wide(rec, t_start_s: float = 100.0, win_s: float = 4.0,
                     depth_bin_um: float = 40.0, fmin_hz: float = 1.0,
                     normalize: str | None = None, title: str | None = None,
                     figsize=(12, 8)):
    """Power against depth across the whole band, on a logarithmic frequency axis.

    The companion depth_power stops at 300 Hz, which is where the interesting
    anatomy is but also where the interesting problems are not. Line noise and
    its harmonics, switching supplies and amplifier trouble all live above it,
    and on a linear axis the decades below 100 Hz are squeezed into nothing.

    Running to Nyquist on a log axis puts both in one figure: laminar structure
    on the left, noise on the right, and any narrow artifact between them
    visible as a vertical stripe crossing every depth.

    Drawn with pcolormesh rather than imshow because a log axis needs real bin
    edges. imshow would lay a log-spaced image on a linear grid and mislabel
    every frequency on it.
    """
    import matplotlib.pyplot as plt
    use_lab_style()

    geom = rec.geometry
    n = rec.n_data_channels
    depths = geom.y[:n] if geom is not None else np.arange(n, dtype=float)

    block = rec.get_traces(t_start_s, t_start_s + win_s)
    freqs, f_edges, edges, shown, label = _wide_power_image(
        [block], rec.fs, depths, depth_bin_um, fmin_hz, normalize)

    fig, ax = plt.subplots(figsize=figsize)
    finite = shown[np.isfinite(shown)]
    vmin, vmax = np.percentile(finite, [2, 98]) if finite.size else (0.0, 1.0)
    mesh = _draw_wide_power(ax, freqs, f_edges, edges, shown, vmin, vmax)
    cbar = fig.colorbar(mesh, ax=ax, pad=0.02)
    cbar.set_label(label)
    ax.set_title(title or f"{rec.path.name}: power against depth to "
                          f"{freqs[-1] / 1000:.0f} kHz, as stored "
                          f"({win_s:.0f} s from {t_start_s:.0f} s)")
    fig.tight_layout()
    return fig


def _wide_power_image(blocks, fs: float, depths, depth_bin_um: float,
                      fmin_hz: float, normalize: str | None = None):
    """Welch power of each (samples, channels) block, averaged over blocks,
    then over the channels in each depth bin. Returns ``(freqs, freq edges,
    depth edges, image in dB (depth, freq), colorbar label)``."""
    from scipy.signal import welch

    depths = np.asarray(depths, dtype=float)
    psd = []
    for block in blocks:
        freqs, pxx = welch(block, fs=fs, nperseg=min(int(fs), block.shape[0]),
                           axis=0)
        psd.append(pxx)
    pxx = np.mean(psd, axis=0)
    keep = freqs >= fmin_hz
    freqs, pxx = freqs[keep], pxx[keep]

    edges = np.arange(depths.min(), depths.max() + depth_bin_um, depth_bin_um)
    if edges.size < 2:
        edges = np.array([depths.min(), depths.min() + depth_bin_um])
    bin_of = np.clip(np.digitize(depths, edges) - 1, 0, len(edges) - 2)
    image = np.array([pxx[:, bin_of == b].mean(axis=1) if np.any(bin_of == b)
                      else np.full(freqs.size, np.nan)
                      for b in range(len(edges) - 1)])       # (depth, freq)

    label = "Power spectral density (dB re 1 µV²/Hz)"
    with np.errstate(divide="ignore", invalid="ignore"):
        shown = 10 * np.log10(image)
    if normalize == "freq":
        shown = shown - np.nanmean(shown, axis=0, keepdims=True)
        label = "Power relative to depth mean (dB)"
    # pcolormesh wants one more edge than value on each axis. Geometric
    # midpoints are the right interior edges for a log axis.
    f_edges = np.concatenate([[freqs[0]], np.sqrt(freqs[:-1] * freqs[1:]),
                              [freqs[-1]]])
    return freqs, f_edges, edges, shown, label


def _draw_wide_power(ax, freqs, f_edges, edges, shown, vmin, vmax):
    from matplotlib.colors import Normalize

    mesh = ax.pcolormesh(f_edges, edges, np.ma.masked_invalid(shown),
                         cmap="viridis", norm=Normalize(vmin=vmin, vmax=vmax),
                         shading="auto")
    ax.set_xscale("log")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel(DEPTH_LABEL)
    ax.set_xlim(freqs[0], freqs[-1])
    despine(ax)
    return mesh


def depth_power_wide_destriped(rec, cleaned, depth_bin_um: float = 40.0,
                               fmin_hz: float = 1.0, title: str | None = None,
                               figsize=(16, 8)):
    """depth_power_wide for what the sorting pipeline's destripe left, beside
    the same seconds and channels as stored.

    ``cleaned`` is the sort's kept windows
    (:class:`~qualitymetrics.pipelinefiles.DestripedWindows`): three seconds,
    early, middle and late, of the destripe's output, the signal Kilosort is
    given before motion interpolation. Both panels average the same three
    seconds of the same channels, and share one color scale, so the
    difference between them is what the destripe removed. Below 300 Hz the
    right panel shows the pipeline's high-pass, not the brain.
    """
    import matplotlib.pyplot as plt
    use_lab_style()

    if cleaned.channels is None:
        raise ValueError("the kept windows name their channels another way "
                         "(a probe-wide sort), so their depths are not known here")
    geom = rec.geometry
    if geom is None:
        raise ValueError("the recording has no site geometry")
    channels = np.asarray(cleaned.channels, dtype=int)
    depths = geom.y[channels]
    raw_blocks, kept_blocks = [], []
    for window in range(cleaned.n_windows):
        i0, i1 = cleaned.core(window)
        kept_blocks.append(cleaned.samples_uv(i0, i1))
        raw_blocks.append(rec.get_traces(i0 / rec.fs, i1 / rec.fs,
                                         channels=channels))
    panels = []
    for blocks in (raw_blocks, kept_blocks):
        panels.append(_wide_power_image(blocks, rec.fs, depths, depth_bin_um,
                                        fmin_hz))
    finite = np.concatenate([p[3][np.isfinite(p[3])] for p in panels])
    vmin, vmax = np.percentile(finite, [2, 98]) if finite.size else (0.0, 1.0)

    fig, axes = plt.subplots(1, 2, figsize=figsize, sharey=True)
    names = ("As stored", "After the pipeline's destripe (Kilosort's input)")
    for ax, (freqs, f_edges, edges, shown, _label), name in zip(axes, panels, names):
        mesh = _draw_wide_power(ax, freqs, f_edges, edges, shown, vmin, vmax)
        ax.set_title(name)
    axes[1].set_ylabel("")
    cbar = fig.colorbar(mesh, ax=axes, pad=0.02)
    cbar.set_label(panels[0][4])
    times = ", ".join(f"{cleaned.core(w)[0] / rec.fs:.0f}"
                      for w in range(cleaned.n_windows))
    fig.suptitle(title or f"{rec.path.name}: power against depth before and "
                          f"after destriping ({cleaned.n_windows} windows of "
                          f"{cleaned.width / rec.fs:.0f} s, from {times} s; "
                          f"{channels.size} sorted channels)", fontsize=11)
    return fig


def noise_cutoff_diagnostic(ks, unit_ids=None, n_units: int = 5,
                            time_bins: int = 120, amp_bins: int = 100,
                            title: str | None = None, figsize=None):
    """Show how the noise cutoff metric arrives at its number, per unit.

    Two panels per unit, following IBL's data portal. Left: spike amplitude
    against time in the session as a density, so a unit that fades or steps is
    obvious. Right: the amplitude histogram the metric actually works on, drawn
    horizontally against the same axis, with the pieces of the formula marked.

    Marked on the histogram:

    * the peak bin, and the 10% of peak line that is the metric's second
      criterion;
    * the high-amplitude quantile the metric takes as its reference, shaded,
      with its mean and one standard deviation;
    * the "first low bin", the second occupied bin from zero, which is the value
      the metric compares against that reference.

    Those last two are what make the number legible. The metric is
    (first low bin - mean of the reference) / std of the reference, so a unit
    whose distribution is strongly peaked near its low end and has a thin
    high-amplitude tail produces an enormous value without anything being wrong
    with the histogram, which is exactly the regime our data sits in.

    The amplitudes are the ones the pipeline's metric read
    (``KilosortResults.noise_cutoff_amplitudes``): each spike's match to its
    template, where the sort kept it, without the few above
    ``MAX_OVER_MEDIAN`` times the unit's median. A unit whose small spikes
    fell below Kilosort's threshold then has a histogram that stops there at
    full height.

    Density is drawn with a 2D histogram rather than mpl-scatter-density, which
    is what IBL uses, to avoid the extra dependency.
    """
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    use_lab_style()

    if unit_ids is None:
        unit_ids = units_spanning_noise_cutoff(ks, n_units)
    unit_ids = [int(u) for u in unit_ids]
    if not unit_ids:
        raise ValueError("no units to show")

    stored = ks.metrics_by_unit()
    amps_all, amp_label = ks.noise_cutoff_amplitudes()
    times_all = ks.spike_times_s
    n = len(unit_ids)
    figsize = figsize or (11, 3.1 * n)
    fig, axes = plt.subplots(n, 2, figsize=figsize, squeeze=False,
                             gridspec_kw={"width_ratios": [3, 1.5],
                                          "wspace": 0.05})

    for row, uid in enumerate(unit_ids):
        sel = ks.spike_clusters == uid
        amps, times = amps_all[sel], times_all[sel]
        left_out = 0
        if ks.match_amplitudes is not None and amps.size:
            kept = amps <= MAX_OVER_MEDIAN * np.median(amps)
            left_out = int((~kept).sum())
            amps, times = amps[kept], times[kept]
        ax_t, ax_h = axes[row]
        if amps.size < 3:
            ax_t.text(0.5, 0.5, f"Unit {uid}: too few spikes",
                      transform=ax_t.transAxes, ha="center", va="center")
            despine(ax_t)
            despine(ax_h)
            continue

        parts = noise_cutoff_parts(amps)
        top = float(np.max(amps))

        # -- amplitude against time, as a density
        counts, xe, ye = np.histogram2d(
            times, amps, bins=[time_bins, amp_bins],
            range=[[0, max(times.max(), 1.0)], [0, top]])
        shown = np.ma.masked_where(counts.T <= 0, counts.T)
        cmap = plt.get_cmap("viridis").copy()
        cmap.set_bad("white")
        ax_t.pcolormesh(xe, ye, shown, cmap=cmap,
                        norm=LogNorm(vmin=1, vmax=max(counts.max(), 2)),
                        shading="auto")
        ax_t.set_ylim(0, top)
        ax_t.set_ylabel(amp_label)
        despine(ax_t)

        # -- the histogram the metric works on
        ax_h.barh(parts["centres"], parts["counts"],
                  height=np.diff(parts["edges"]).mean(), color="0.35",
                  linewidth=0)
        ax_h.axvline(PERCENT_THRESHOLD * parts["peak_height"], color="tab:blue",
                     lw=1.2, ls="--",
                     label=f"{PERCENT_THRESHOLD:.0%} of peak bin")
        if parts["high_idx"].size:
            lo = parts["centres"][parts["high_idx"][0]]
            ax_h.axhspan(lo, top, color="tab:orange", alpha=0.13, zorder=0)
            ax_h.axvline(parts["mean_high"], color="tab:orange", lw=1.2,
                         label="Mean of reference tail")
            if np.isfinite(parts["std_high"]):
                ax_h.axvspan(parts["mean_high"] - parts["std_high"],
                             parts["mean_high"] + parts["std_high"],
                             color="tab:orange", alpha=0.22, zorder=0)
        if np.isfinite(parts["first_low"]):
            ax_h.axvline(parts["first_low"], color="crimson", lw=1.2,
                         label="First low bin")
        ax_h.set_ylim(0, top)
        ax_h.set_yticklabels([])
        ax_h.set_xlabel("Spikes in bin (count)")
        despine(ax_h)
        if row == 0:
            ax_h.legend(loc="upper right", fontsize=7)

        reported = (stored.get(uid, {}) or {}).get("noise_cutoff")
        drawn = parts["cutoff"]
        # If the drawing and the pipeline disagree, say so on the figure rather
        # than letting a reader trust a picture of a different calculation.
        agree = (reported is None or not np.isfinite(reported)
                 or not np.isfinite(drawn)
                 or abs(reported - drawn) <= 0.02 * max(abs(reported), 1.0))
        pct = (100.0 * parts["first_low"] / parts["peak_height"]
               if parts["peak_height"] else float("nan"))
        # Both halves of the rule: a high cutoff with a small lowest bin passes.
        verdict = "pass" if np.isfinite(drawn) and (
            drawn <= NC_THRESHOLD
            or parts["first_low"] <= PERCENT_THRESHOLD * parts["peak_height"]) else "fail"
        colour = "tab:green" if verdict == "pass" else "crimson"
        note = "" if agree else f"  (pipeline recorded {reported:.2f})"
        ax_t.set_title(
            f"Unit {uid}: noise cutoff {drawn:,.1f} ({verdict} at "
            f"{NC_THRESHOLD:.0f}), first low bin {pct:.0f}% of peak, "
            f"{amps.size:,} spikes"
            + (f", {left_out:,} over {MAX_OVER_MEDIAN:g}x the median left out"
               if left_out else "") + note, fontsize=9, color=colour)

    axes[-1][0].set_xlabel(TIME_LABEL)
    fig.suptitle(title or ks.title("Noise cutoff, and how it is computed"),
                 fontsize=12)
    # subplots_adjust rather than tight_layout: the two columns are deliberately
    # butted together by the gridspec, and tight_layout would pull them apart
    # again and warn that it cannot honour the width ratios.
    fig.subplots_adjust(left=0.09, right=0.98, top=1 - 0.5 / max(n, 1),
                        bottom=0.06, hspace=0.55, wspace=0.05)
    return fig


def units_spanning_noise_cutoff(ks, n_units: int = 5, min_spikes: int = 100):
    """Units evenly spread across the recorded range of noise cutoff values.

    Picked from what the pipeline recorded, so the examples represent the
    distribution actually in the data rather than the ones that happen to be
    interesting.
    """
    stored = ks.metrics_by_unit()
    have = [(u, v.get("noise_cutoff")) for u, v in stored.items()
            if v.get("noise_cutoff") is not None
            and np.isfinite(v["noise_cutoff"])
            and ks.n_spikes.get(u, 0) >= min_spikes]
    if not have:
        counts = ks.n_spikes
        return [u for u, _ in sorted(counts.items(),
                                     key=lambda kv: -kv[1])[:n_units]]
    have.sort(key=lambda uv: uv[1])
    idx = np.linspace(0, len(have) - 1, min(n_units, len(have)))
    return [have[int(round(i))][0] for i in idx]
