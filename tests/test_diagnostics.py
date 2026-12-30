"""Round 4: waveform spacing, the noise cutoff diagnostic, and wideband power."""
from __future__ import annotations

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")

from qualitymetrics import KilosortResults, RawRecording, plots  # noqa: E402

from .conftest import UV_PER_BIT  # noqa: E402


@pytest.fixture(autouse=True)
def _close_figures():
    import matplotlib.pyplot as plt
    yield
    plt.close("all")


@pytest.fixture
def ks(sorter_output):
    return KilosortResults.load(sorter_output, uv_per_bit=UV_PER_BIT,
                                label="TEST 2026-01-01 imec0_shank0")


@pytest.fixture
def rec(recording_dir):
    with RawRecording.open(recording_dir) as r:
        yield r


def test_waveform_rows_keep_whitespace_between_channels(rec, ks):
    """The trace cloud must not run into the row above it.

    Scaling only by the peak made a quiet unit's noise cloud span three rows.
    Scaling only by the noise threw a loud unit's mean many rows clear of its
    own channel. The rule takes whichever of the two is tighter.
    """
    import matplotlib.pyplot as plt

    from qualitymetrics.plots.rawviews import _site_spacing

    uid = int(ks.unit_ids[0])
    t_ms, stack, chans = plots.spike_snippets(rec, ks, uid, n_waveforms=30,
                                              n_channels=12)
    pos = np.asarray(ks.channel_positions)[np.asarray(chans, dtype=int)]
    _dx, dy = _site_spacing(pos)

    _fig, ax = plt.subplots()
    y_scale = plots.draw_waveforms_on_probe(ax, ks, t_ms, stack, chans)

    noise_uv = float(np.median(np.std(stack, axis=0)))
    # The cloud spans roughly plus or minus 2.5 standard deviations, and that
    # has to fit inside one row for the channels to read separately.
    assert 5.0 * noise_uv * y_scale < dy, "trace clouds would touch"


def test_noise_cutoff_diagnostic_redraws_the_metric_faithfully(ks):
    """The figure recomputes the intermediates; they must match the metric.

    ``metrics.noise_cutoff`` is vendored verbatim from ibllib and must stay that
    way, so ``noise_cutoff_parts`` repeats its arithmetic. If the two drift
    apart, the picture is of a different calculation than the number beside it.
    """
    from qualitymetrics.metrics import noise_cutoff, noise_cutoff_parts

    amps = ks.spike_amplitudes_uv()
    checked = 0
    for uid in ks.unit_ids:
        mine = amps[ks.spike_clusters == uid]
        if mine.size < 50:
            continue
        _passed, cutoff, first_low = noise_cutoff(mine)
        parts = noise_cutoff_parts(mine)
        if np.isfinite(cutoff):
            assert parts["cutoff"] == pytest.approx(cutoff, rel=1e-9)
            assert parts["first_low"] == pytest.approx(first_low, rel=1e-9)
            checked += 1
    assert checked > 0, "no unit was actually compared"


def test_noise_cutoff_parts_uses_the_metrics_defaults():
    """``noise_cutoff_parts`` hardcodes ``n_bins=100`` and ``quantile_length=0.25``.

    ``noise_cutoff`` is vendored verbatim, so its defaults can't refer to a shared
    constant. If they change, update ``noise_cutoff_parts`` to match.
    """
    import inspect

    from qualitymetrics.metrics import noise_cutoff

    defaults = inspect.signature(noise_cutoff).parameters
    assert defaults["n_bins"].default == 100
    assert defaults["quantile_length"].default == 0.25


def test_noise_cutoff_diagnostic_builds_and_labels_its_pieces(ks):
    fig = plots.noise_cutoff_diagnostic(ks, n_units=2, time_bins=20,
                                        amp_bins=20)
    text = " ".join(t.get_text() for t in fig.findobj(
        match=lambda o: hasattr(o, "get_text")))
    assert "noise cutoff" in text.lower()
    assert "first low bin" in text.lower()
    assert "µV" in text


def test_units_spanning_noise_cutoff_returns_distinct_units(ks):
    picks = plots.units_spanning_noise_cutoff(ks, n_units=3, min_spikes=1)
    assert 1 <= len(picks) <= 3
    assert len(set(picks)) == len(picks)


def test_wideband_depth_power_runs_to_nyquist_on_a_log_axis(rec):
    """The point of this one is the noise above 300 Hz, so it has to reach it."""
    fig = plots.depth_power_wide(rec, t_start_s=0.5, win_s=2.0)
    ax = fig.axes[0]
    assert ax.get_xscale() == "log"
    assert ax.get_xlim()[1] > rec.fs / 2 * 0.9, "does not reach Nyquist"
    assert "µm" in ax.get_ylabel()


def test_the_narrow_depth_power_is_still_there(rec):
    """Keeping both was the request; the wideband one does not replace it."""
    fig = plots.depth_power(rec, t_start_s=0.5, win_s=1.0)
    assert fig.axes[0].get_xscale() == "linear"


def _keep_matches(ks, threshold=8.0):
    """Give a loaded sort the match_amplitudes.npy SortingManager keeps: the
    first unit's is cut off at the threshold, the others' are well above it."""
    rng = np.random.default_rng(0)
    units = np.unique(ks.spike_clusters)
    match = np.empty(ks.spike_clusters.size, np.float32)
    for uid in units:
        sel = np.flatnonzero(ks.spike_clusters == uid)
        draw = rng.normal(8.0 if uid == units[0] else 40.0, 3.0, 20 * sel.size)
        match[sel] = draw[draw > threshold][:sel.size]
        match[sel[0]] = 2000.0  # an artifact, which would set the bins
    np.save(ks.path / "match_amplitudes.npy", match)
    return KilosortResults.load(ks.path, uv_per_bit=UV_PER_BIT), match


def test_the_cutoff_and_its_figure_read_the_match_where_the_sort_kept_it(ks):
    from qualitymetrics.metrics import noise_cutoff, phy_metrics_from_results

    before, label = ks.noise_cutoff_amplitudes()
    assert label == "Spike amplitude (µV)"
    assert np.array_equal(before, ks.spike_amplitudes_uv())

    kept, match = _keep_matches(ks)
    amps, label = kept.noise_cutoff_amplitudes()
    assert np.array_equal(amps, match) and "Match" in label
    uid = int(np.unique(kept.spike_clusters)[0])
    drawn = plots.noise_cutoff_diagnostic(kept, unit_ids=[uid])
    assert drawn.axes[0].get_ylabel() == label
    mine = match[kept.spike_clusters == uid]
    expected = noise_cutoff(mine[mine < 2000.0])[1]
    assert "1 over 5x the median left out" in drawn.axes[0].get_title()
    assert f"noise cutoff {expected:,.1f}" in drawn.axes[0].get_title()
    kept.metrics_by_unit = dict  # as a sort whose metrics were never stored
    found = phy_metrics_from_results(kept, write=False)["NoiseCutoff"]
    assert found[uid] == pytest.approx(expected)


def test_matches_that_do_not_fit_the_spikes_are_refused(ks):
    from qualitymetrics import KsError

    np.save(ks.path / "match_amplitudes.npy", np.ones(3, np.float32))
    with pytest.raises(KsError, match="3 entries"):
        KilosortResults.load(ks.path, uv_per_bit=UV_PER_BIT).noise_cutoff_amplitudes()
