"""Tests for the Jiao et al. (2023) Table 3 reference values in jeans_equation.py."""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import numpy
import astropy.units as units
from astropy.table import Table

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from mw_dynamics import jeans_equation, dynamics


def test_table3_shape_and_range():
    table = jeans_equation.JIAO_2023_TABLE3
    assert table.shape == (18, 3)
    numpy.testing.assert_allclose(table[:, 0], numpy.arange(9.5, 27.0, 1.0))
    assert numpy.all(table[:, 2] > 0)


def test_jiao_2023_rotation_curve_units():
    jiao = jeans_equation.jiao_2023_rotation_curve()
    assert jiao["R_bin"].unit == units.kpc
    assert jiao["Vc"].unit == units.km / units.s
    assert jiao["sigma_Vc"].unit == units.km / units.s
    assert float(jiao["Vc"][0]) == 221.75


def test_values_removed_from_dynamics():
    assert not hasattr(dynamics, "JIAO_2023_TABLE3")
    assert not hasattr(dynamics, "plot_radial_gradient_comparison")


def test_plot_rotation_curve_overlays_jiao(monkeypatch):
    import matplotlib.pyplot as plt
    monkeypatch.setattr(plt, "show", lambda: None)
    R = numpy.arange(9.5, 30.0, 1.0)
    result = Table()
    result["R_bin"] = R * units.kpc
    result["N_stars"] = numpy.full(len(R), 500)
    for name in ("term_1", "term_2", "term_3", "term_4"):
        result[name] = numpy.full(len(R), 1.0e4) * units.km**2 / units.s**2
    result["Vc_squared"] = numpy.full(len(R), 4.8e4) * units.km**2 / units.s**2
    result["Vc"] = numpy.sqrt(result["Vc_squared"])
    result.meta["included_terms"] = ["term_1", "term_2", "term_3"]

    jeans_equation.plot_rotation_curve(result)
    labels = plt.gcf().axes[0].get_legend_handles_labels()[1]
    assert "Jiao et al. (2023), Table 3" in labels
    plt.close("all")

    jeans_equation.plot_rotation_curve(result, show_jiao_2023=False)
    labels = plt.gcf().axes[0].get_legend_handles_labels()[1]
    assert "Jiao et al. (2023), Table 3" not in labels
    plt.close("all")


def test_jiao_overlay_limited_to_our_R_range(monkeypatch):
    import matplotlib.pyplot as plt
    monkeypatch.setattr(plt, "show", lambda: None)
    R = numpy.arange(11.5, 20.0, 1.0)            # our results: 11.5 - 19.5 kpc
    result = Table()
    result["R_bin"] = R * units.kpc
    result["N_stars"] = numpy.full(len(R), 500)
    for name in ("term_1", "term_2", "term_3", "term_4"):
        result[name] = numpy.full(len(R), 1.0e4) * units.km**2 / units.s**2
    Vc2 = numpy.full(len(R), 4.8e4)
    Vc2[-1] = -1.0                                # last bin: V_c = NaN
    result["Vc_squared"] = Vc2 * units.km**2 / units.s**2
    result["Vc"] = numpy.sqrt(numpy.where(Vc2 >= 0, Vc2, numpy.nan)) * units.km / units.s
    result.meta["included_terms"] = ["term_1", "term_2", "term_3"]

    jeans_equation.plot_rotation_curve(result)
    ax = plt.gcf().axes[0]
    container = ax.containers[0]                  # the Jiao errorbar
    x = container.lines[0].get_xdata()
    numpy.testing.assert_allclose(x, numpy.arange(11.5, 19.0, 1.0))
    plt.close("all")
