import numpy
import matplotlib.pyplot as plt
from IPython.display import display
import astropy.units as units
from astropy.table import Table

# ======================================================================
#  Jeans Equation - Calculating Rotation Curve
# ======================================================================

def jeans_equation(DATASET, h_R,
                   include_term_1=True,
                   include_term_2=True,
                   include_term_3=True,
                   include_term_4=True):
    """
    Circular velocity from the Jeans equation (Jiao et al. 2023, Eq. 2):

        V_c^2 = <V_phi^2> + ((R - h_R)/h_R) <V_R^2> - R d<V_R^2>/dR - R d<V_R V_z>/dz
                 term_1          term_2                  term_3           term_4

    Each `include_term_N` switch decides whether that term is added to V_c^2.
    Example - neglecting the cross term as in Jiao et al. (2023):
        jeans_equation(table, h_R=2.5, include_term_4=False)
    """

    # Converting the R_bin expressions to numerical float values
    R = numpy.asarray(DATASET["R_bin"], dtype=float)

    # 1st term of equation
    term_1 = numpy.asarray(DATASET["mean_azimuthal_velocity_squared"], dtype=float)

    # 2nd term of equation
    term_2 = ((R - h_R)/h_R) * numpy.asarray(DATASET["mean_radial_velocity_squared"], dtype=float)

    # 3rd term of equation
    term_3 = -R * numpy.asarray(DATASET["dVR2_dR"], dtype=float)

    # 4th term of equation
    term_4 = -R * numpy.asarray(DATASET["vertical_gradient_crossTerm"], dtype=float)

    # Selecting the terms to be included in the equation
    terms = {
        "term_1": (term_1, include_term_1),
        "term_2": (term_2, include_term_2),
        "term_3": (term_3, include_term_3),
        "term_4": (term_4, include_term_4),
    }
    included = [name for name, (_, use) in terms.items() if use]
    if not included:
        raise ValueError("At least one term must be included in the Jeans equation.")
    print("Terms included in the Jeans equation:", ", ".join(included))

    # Summing only the selected terms
    Vc_squared = numpy.zeros_like(R)
    for value, use in terms.values():
        if use:
            Vc_squared = Vc_squared + value

    # Circular velocity (negative V_c^2 values have no physical meaning -> NaN)
    Vc = numpy.sqrt(numpy.where(Vc_squared >= 0, Vc_squared, numpy.nan))

    # Output table
    result = Table()
    result["R_bin"] = R * units.kpc
    result["N_stars"] = DATASET["N_stars"]
    for name, (value, use) in terms.items():
        result[name] = value * units.km**2 / units.s**2
    result["Vc_squared"] = Vc_squared * units.km**2 / units.s**2
    result["Vc"] = Vc * units.km / units.s
    result.meta["included_terms"] = included
    result.meta["h_R_kpc"] = h_R

    print("\n=== Jeans Equation Terms and Circular Velocity ===")
    display(result)
    return result


# ======================================================================
#  Reference Data - Jiao et al. (2023), A&A 678, A208, Table 3
# ======================================================================

# Circular velocity of Jiao et al. (2023), Table 3
# Columns: R [kpc], V_c [km/s], sigma_Vc [km/s]
JIAO_2023_TABLE3 = numpy.array([
    [9.5, 221.75, 3.17], [10.5, 223.32, 3.02], [11.5, 220.72, 3.47], [12.5, 222.92, 3.19],
    [13.5, 224.16, 3.48], [14.5, 221.60, 4.20], [15.5, 218.79, 4.75], [16.5, 216.38, 4.96],
    [17.5, 213.48, 6.13], [18.5, 209.17, 4.42], [19.5, 206.25, 4.63], [20.5, 202.54, 4.40],
    [21.5, 197.56, 4.62], [22.5, 197.00, 3.81], [23.5, 191.62, 12.95], [24.5, 187.12, 8.06],
    [25.5, 181.44, 19.58], [26.5, 175.68, 24.68],
])


def jiao_2023_rotation_curve():
    """
    Returns Table 3 of Jiao et al. (2023) as an astropy Table with units:
    R_bin [kpc], Vc [km/s], sigma_Vc [km/s].
    """
    table = Table()
    table["R_bin"] = JIAO_2023_TABLE3[:, 0] * units.kpc
    table["Vc"] = JIAO_2023_TABLE3[:, 1] * units.km / units.s
    table["sigma_Vc"] = JIAO_2023_TABLE3[:, 2] * units.km / units.s
    table.meta["reference"] = "Jiao et al. (2023), A&A 678, A208, Table 3"
    return table


# ======================================================================
#  Plotting the Rotation Curve and the Jeans Equation Terms
# ======================================================================

TERM_LABELS = {
    "term_1": r"$\langle V_\phi^2 \rangle$",
    "term_2": r"$\frac{R - h_R}{h_R} \langle V_R^2 \rangle$",
    "term_3": r"$-R \, \partial \langle V_R^2 \rangle / \partial R$",
    "term_4": r"$-R \, \partial \langle V_R V_z \rangle / \partial z$",
}
TERM_COLORS = {"term_1": "tab:blue", "term_2": "tab:orange",
               "term_3": "tab:green", "term_4": "tab:red"}


def plot_rotation_curve(result, show_jiao_2023=True):
    """
    Plots the output table of `jeans_equation`:
      - top panel: circular velocity V_c against R (rotation curve);
        if `show_jiao_2023` is True, the Table 3 values of Jiao et al. (2023)
        are overlaid with their error bars (sigma_Vc) for comparison, only
        within the R range covered by our own V_c values
      - bottom panel: contribution of each term to V_c^2 against R
    Terms excluded from the equation are drawn as faded dashed lines.
    """
    R = numpy.asarray(result["R_bin"], dtype=float)
    N_stars = numpy.asarray(result["N_stars"], dtype=float)
    Vc = numpy.asarray(result["Vc"], dtype=float)
    Vc_squared = numpy.asarray(result["Vc_squared"], dtype=float)
    included = result.meta.get("included_terms", list(TERM_LABELS))
    marker_size = numpy.clip(numpy.sqrt(N_stars) / 2, 20, 120)

    fig, (ax_vc, ax_terms) = plt.subplots(2, 1, figsize=(10, 9), sharex=True,
                                          gridspec_kw={"height_ratios": [1, 1.2]})

    # --- Top panel: Rotation curve ---
    ax_vc.plot(R, Vc, color="black", linewidth=1.5, alpha=0.6)
    ax_vc.scatter(R, Vc, s=marker_size, color="black", zorder=3, label="$V_c$ (this work)")
    if show_jiao_2023:
        # Only the Jiao et al. (2023) values inside the R range of our own
        # V_c results are drawn (bins where V_c could not be computed are ignored)
        jiao = jiao_2023_rotation_curve()
        R_jiao = numpy.asarray(jiao["R_bin"], dtype=float)
        R_valid = R[numpy.isfinite(Vc)]
        in_range = (R_jiao >= R_valid.min()) & (R_jiao <= R_valid.max())
        ax_vc.errorbar(R_jiao[in_range],
                       numpy.asarray(jiao["Vc"], dtype=float)[in_range],
                       yerr=numpy.asarray(jiao["sigma_Vc"], dtype=float)[in_range],
                       fmt="s", color="tab:red", markersize=5, capsize=3, zorder=2,
                       label="Jiao et al. (2023), Table 3")
    ax_vc.set_ylabel("Circular Velocity, $V_c$ [km/s]")
    ax_vc.set_title("Milky Way Rotation Curve from the Jeans Equation "
                    "(marker size grows with the number of stars)")
    ax_vc.text(0.98, 0.95, "Included: " + ", ".join(included),
               transform=ax_vc.transAxes, ha="right", va="top", fontsize=9,
               bbox=dict(boxstyle="round", facecolor="white", alpha=0.8))
    ax_vc.grid(True, linestyle="--", alpha=0.5)
    ax_vc.legend(loc="lower left")

    # --- Bottom panel: Contribution of each term to V_c^2 ---
    ax_terms.axhline(0, color="gray", linewidth=0.8)
    for name, label in TERM_LABELS.items():
        values = numpy.asarray(result[name], dtype=float)
        if name in included:
            ax_terms.plot(R, values, "o-", color=TERM_COLORS[name], linewidth=1.5,
                          markersize=4, label=label)
        else:
            ax_terms.plot(R, values, "o--", color=TERM_COLORS[name], linewidth=1.0,
                          markersize=3, alpha=0.35, label=label + " (excluded)")
    ax_terms.plot(R, Vc_squared, "s-", color="black", linewidth=2, markersize=5,
                  label=r"$V_c^2$ (sum of included terms)")
    ax_terms.set_yscale("symlog", linthresh=1e3)
    ax_terms.set_xlabel("Galactocentric Radius, $R$ [kpc]")
    ax_terms.set_ylabel(r"Contribution to $V_c^2$ [(km/s)$^2$]")
    ax_terms.set_title("Contribution of Each Term of the Jeans Equation")
    ax_terms.grid(True, linestyle="--", alpha=0.5)
    ax_terms.legend(fontsize=9, loc="best")
    ax_terms.set_xticks(numpy.arange(numpy.floor(R.min()), numpy.ceil(R.max()) + 1, 1))

    plt.tight_layout()
    plt.show()
