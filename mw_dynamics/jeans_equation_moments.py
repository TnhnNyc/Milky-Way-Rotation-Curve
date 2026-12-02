import io
import contextlib
import numpy
import pandas
import matplotlib.pyplot as plt
from IPython.display import display
from mw_dynamics import dynamics
import astropy.units as units
from astropy.table import Table

# ======================================================================
#  Units of the Table Columns
# ======================================================================

COLUMN_UNITS = {
    "R_bin": units.kpc,
    "Z_bin": units.kpc,
    "mean_radial_velocity": units.km / units.s,
    "mean_azimuthal_velocity": units.km / units.s,
    "mean_vertical_velocity": units.km / units.s,
    "sigma_radial": units.km / units.s,
    "sigma_phi": units.km / units.s,
    "sigma_vertical": units.km / units.s,
    "mean_radial_velocity_squared": (units.km / units.s)**2,
    "mean_azimuthal_velocity_squared": (units.km / units.s)**2,
    "mean_vertical_velocity_squared": (units.km / units.s)**2,
    "mean_cross_term": (units.km / units.s)**2,
    "mean_VR2_smooth": (units.km / units.s)**2,
    "fit_residual": (units.km / units.s)**2,
    "dVR2_dR": (units.km / units.s)**2 / units.kpc,
    "3rd_term": (units.km / units.s)**2,
    "vertical_gradient_crossTerm": (units.km / units.s)**2 / units.kpc,
}

def display_with_units(table):
    """
    Show a pandas table as an astropy Table, so that the unit of each
    column is written under its name. The original pandas table is not
    changed.
    """
    values = table.copy()
    # Categorical bin columns (from pandas.cut) are converted to float numbers
    for column in ("R_bin", "Z_bin"):
        if column in values.columns:
            values[column] = values[column].astype(float)

    column_units = {c: u for c, u in COLUMN_UNITS.items() if c in values.columns}
    display(Table.from_pandas(values, units=column_units))


# ======================================================================
#  Binning Process
# ======================================================================

# 1x. Binning Process
def binning_process(LOWER_EDGE, UPPER_EDGE, BIN_WIDTH, DATASET, REF_NAME,
                    COLUMN_NAME, ACCEPTABLE_STAR_COUNT):
    step_1 = definition_bin_edges(LOWER_EDGE, UPPER_EDGE, BIN_WIDTH)
    step_2 = definition_bin_centers(step_1)
    step_3 = classify_data_points(DATASET, REF_NAME, COLUMN_NAME, step_1, step_2)
    step_4 = number_star(step_3, COLUMN_NAME, ACCEPTABLE_STAR_COUNT)
    step_5 = grouping_data_points(step_3, step_4, COLUMN_NAME)
    return step_5
    
# 1a. Definition Bin Edges and Centers
def definition_bin_edges(LOWER_EDGE, UPPER_EDGE, BIN_WIDTH):
    bin_edges = numpy.arange(LOWER_EDGE, UPPER_EDGE+BIN_WIDTH, BIN_WIDTH)
    print("Bin edges: ", bin_edges)
    return bin_edges

def definition_bin_centers(bin_edges):
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    print("\nBin centers: ", bin_centers)
    return bin_centers


# 1b. Applying Binning Process to Dataset
def classify_data_points(DATASET, REF_NAME, COLUMN_NAME, bin_edges, bin_centers):
    assigned_bins = DATASET.copy()
    assigned_bins[COLUMN_NAME] = pandas.cut(
        DATASET[REF_NAME],
        bins = bin_edges,
        labels = bin_centers,
        right = False,
        include_lowest = True
    )
    print("\n=== All RGB Stars ===")
    display(assigned_bins)
    return assigned_bins

# 1c. Counting Number of Star Samples
def number_star(assigned_bins, COLUMN_NAME, ACCEPTABLE_STAR_COUNT):
    star_counts = (assigned_bins.groupby(COLUMN_NAME, observed=False).size()
                                .reset_index(name="N_stars"))
    display(star_counts)

    usable_groups = star_counts[star_counts["N_stars"] >= ACCEPTABLE_STAR_COUNT]
    print("\n=== Usable Bin Groups ===")
    display(usable_groups)
    return usable_groups

# 1d. Grouping Data Points According to the "usable_groups" Parameter
def grouping_data_points(assigned_bins, usable_groups, COLUMN_NAME):
    usable_sample = assigned_bins[assigned_bins[COLUMN_NAME].isin(usable_groups[COLUMN_NAME])].copy()
    print("\n=== Usable RGB Stars to Analyze ===")
    display(usable_sample)
    print(f"Number of stars used for velocity-moment analysis:{len(usable_sample)}")
    #bin_categories = usable_sample.groupby("R_bin", observed=True)
    return usable_sample


# ======================================================================
#  Pre-preparation for the Jeans Equation
# ======================================================================

# 1a. First-Order Mean Velocities and Velocity Dispersions
def first_order_velocity_moments(usable_sample,
                                 RADIAL_VELOCITY,
                                 AZIMUTHAL_VELOCITY,
                                 VERTICAL_VELOCITY
                                 ):
    first_order_velocity_dispersion_table = usable_sample.groupby("R_bin", observed=True).agg(
        # Number of stars
        N_stars = (RADIAL_VELOCITY, "count"),

        # Mean velocities
        mean_radial_velocity = (RADIAL_VELOCITY, "mean"),
        mean_azimuthal_velocity = (AZIMUTHAL_VELOCITY, "mean"),
        mean_vertical_velocity = (VERTICAL_VELOCITY, "mean"),

        # Velocity dispersions
        sigma_radial = (RADIAL_VELOCITY, population_std),
        sigma_phi = (AZIMUTHAL_VELOCITY, population_std),
        sigma_vertical = (VERTICAL_VELOCITY, population_std)
    ).reset_index()

    display_with_units(first_order_velocity_dispersion_table)
    return first_order_velocity_dispersion_table

def population_std(values):
    return numpy.std(values, ddof=0)


# 1b. Second-Order Mean Velocities
def second_order_velocity_moments(first_order_velocity_dispersion_table):
    values = first_order_velocity_dispersion_table.copy()

    mean_radial_velocity_squared = (values["mean_radial_velocity"]**2 +
                                    values["sigma_radial"]**2)
    mean_azimuthal_velocity_squared = (values["mean_azimuthal_velocity"]**2 +
                                    values["sigma_phi"]**2)
    mean_vertical_velocity_squared = (values["mean_vertical_velocity"]**2 +
                                    values["sigma_vertical"]**2)

    # Creating a table
    second_order_velocity_moments_table = pandas.DataFrame({
        "R_bin": values["R_bin"],
        "N_stars": values["N_stars"],
        "mean_radial_velocity_squared": mean_radial_velocity_squared,
        "mean_azimuthal_velocity_squared": mean_azimuthal_velocity_squared,
        "mean_vertical_velocity_squared": mean_vertical_velocity_squared
    })

    display_with_units(second_order_velocity_moments_table)
    return second_order_velocity_moments_table


# 1c. Cross-Term Moments
def cross_term_moment(usable_sample, RADIAL_VELOCITY, VERTICAL_VELOCITY):
    values = usable_sample.copy()

    # Calculating the cross term (V_R * V_z) for each individual star
    values["cross_term"] = values[RADIAL_VELOCITY] * values[VERTICAL_VELOCITY]
    
    # Calculating <V_R V_z> in each radial bin
    cross_term_table = values.groupby("R_bin", observed=True).agg(
        # Number of stars
        N_stars = (RADIAL_VELOCITY, "count"),

        # Cross term values
        mean_cross_term = ("cross_term", "mean")
        ).reset_index()

    display_with_units(cross_term_table)
    return cross_term_table


# 1d. Radial Gradient of the Radial Velocity Moment
def radial_gradient(second_order_velocity_moments_table, method="parabola",
                    usable_sample=None, RADIAL_VELOCITY="vR_kms", RADIUS="R_kpc",
                    show=True):
    """
    Radial gradient d<V_R^2>/dR in each radial bin.

    method:
      "parabola"     : 2nd-degree polynomial is fitted to all bins and
                       differentiated.
      "local_linear" : In each bin, a straight line is fitted (weights = sqrt(N)) to
                       that bin and its two neighbours; the slope is the gradient.
                       The first and last bins use only one neighbour.
      "shifted_bins" : For each bin centre R, the stars are regrouped into
                       two 1-kpc bins, [R-1, R) and [R, R+1).
                       Gradient = (<V_R^2>_right - <V_R^2>_left) / (R_right - R_left),
                       where R_left and R_right are the mean radii of the stars in the
                       two bins. Needs the star table (`usable_sample`).
    """
    if method not in dynamics.GRADIENT_METHODS:
        raise ValueError(f"method must be one of {dynamics.GRADIENT_METHODS}, not '{method}'")

    values = second_order_velocity_moments_table.copy()
    R = values["R_bin"].to_numpy(dtype=float)
    VR2 = values["mean_radial_velocity_squared"].to_numpy(dtype=float)
    N_stars = values["N_stars"].to_numpy(dtype=float)
    weights = numpy.sqrt(N_stars)

    if method == "parabola":
        VR2_smooth, dVR2_dR = dynamics.fit_polynomial_derivative(R, VR2, weights, degree=2)

    elif method == "local_linear":
        VR2_smooth, dVR2_dR = dynamics.local_linear_derivative(R, VR2, weights)

    else:  # shifted_bins
        if usable_sample is None:
            raise ValueError("method='shifted_bins' needs the star table: usable_sample=...")
        # <V_R^2> = mean(V_R^2) = <V_R>^2 + sigma_R^2 (Eq. 3)
        dVR2_dR = dynamics.shifted_bins_derivative(
            R, usable_sample[RADIUS], usable_sample[RADIAL_VELOCITY]**2)
        VR2_smooth = VR2  # no smoothing: the measured values are kept

    # Generating a table
    radial_gradient_table = pandas.DataFrame({
        "R_bin": values["R_bin"],
        "N_stars": values["N_stars"],
        "mean_VR2_smooth": VR2_smooth,
        "dVR2_dR": dVR2_dR,
        "fit_residual": VR2 - VR2_smooth,
    })
    radial_gradient_table.attrs["method"] = method

    if show:
        print(f"Gradient method: {dynamics.GRADIENT_METHOD_LABELS[method]}")
        display_with_units(radial_gradient_table)
        dynamics.plot_radial_gradient_fit(second_order_velocity_moments_table, radial_gradient_table)

    return radial_gradient_table

def plot_other_radial_gradient_methods(second_order_velocity_moments_table, radial_gradient_table,
                                       usable_sample=None, RADIAL_VELOCITY="vR_kms",
                                       RADIUS="R_kpc"):
    """
    Plot d<V_R^2>/dR for the gradient methods that were NOT selected in
    radial_gradient(), one figure per method, for visual comparison only.

    The selected method is read from radial_gradient_table.attrs["method"].
    The gradients of the other methods are computed only inside this function:
    nothing is returned and no table is changed, so they never enter the
    Jeans equation or any later calculation.
    """
    selected_method = radial_gradient_table.attrs.get("method", "parabola")
    print(f"Selected gradient method (used in all calculations): "
          f"{dynamics.GRADIENT_METHOD_LABELS[selected_method]}")

    for method in dynamics.GRADIENT_METHODS:
        if method == selected_method:
            continue
        if method == "shifted_bins" and usable_sample is None:
            print(f"Skipped '{method}': it needs the star table (usable_sample=...).")
            continue
        print(f"\nFor comparison only (not used): {dynamics.GRADIENT_METHOD_LABELS[method]}")
        comparison_table = radial_gradient(second_order_velocity_moments_table, method=method,
                                           usable_sample=usable_sample,
                                           RADIAL_VELOCITY=RADIAL_VELOCITY, RADIUS=RADIUS,
                                           show=False)
        dynamics.plot_radial_gradient_fit(second_order_velocity_moments_table, comparison_table)


# 1e. Vertical Gradient of the Cross Term
def vertical_gradient_crossTerm(usable_sample_z, RADIAL_VELOCITY, VERTICAL_VELOCITY):
    values = usable_sample_z.copy()

    # Calculating the cross term (V_R * V_z) for each individual star
    values["cross_term"] = values[RADIAL_VELOCITY] * values[VERTICAL_VELOCITY]
    display(values)
    
    # Calculating <V_R V_z> in each radial bin
    table = values.groupby(["R_bin", "Z_bin"], observed=True).agg(
        # Number of stars
        N_stars = ("cross_term", "count"),

        # Mean cross term
        mean_cross_term = ("cross_term", "mean")
        ).reset_index()
    display(table)

    # Slope of <V_R V_z> along Z for each R bin
    results = []

    for R_bin, group in table.groupby("R_bin", observed=True):
        group = group.sort_values("Z_bin")
        z = group["Z_bin"].to_numpy(dtype=float)

        mean_cross_term = group["mean_cross_term"].to_numpy(dtype=float)
        N_stars = group["N_stars"].to_numpy(dtype=float)
        weights = numpy.sqrt(N_stars)

        # Evaluating fit function
        _, slope_at_zero = dynamics.fit_polynomial_derivative(
            z, mean_cross_term, weights, degree=1, eval_at=numpy.array([0.0])
        )

        results.append({
            "R_bin": float(R_bin),
            "N_stars": int(N_stars.sum()),
            "vertical_gradient_crossTerm": slope_at_zero[0],
        })

    vertical_gradient_table = pandas.DataFrame(results)

    display_with_units(vertical_gradient_table)
    plot_vertical_gradient_fit(table, vertical_gradient_table)
    return vertical_gradient_table

def plot_vertical_gradient_fit(cross_term_Rz_table, vertical_gradient_table):
    """
    Figure 1: one small panel per radial bin. Each panel shows the mean cross
    term <V_R V_z> in the z bins (points) and the straight line fitted in
    vertical_gradient_crossTerm(). The slope of this line is the vertical gradient.

    Figure 2: the vertical gradient of every radial bin against R, i.e. the
    values that enter the 4th term of the Jeans equation.
    """
    R_bins = vertical_gradient_table["R_bin"].to_numpy(dtype=float)

    # ---------- Figure 1: <V_R V_z> against z in each radial bin ----------
    n_columns = 4
    n_rows = int(numpy.ceil(len(R_bins) / n_columns))
    fig, axes = plt.subplots(n_rows, n_columns, figsize=(14, 3.0 * n_rows), sharex=True)
    axes = numpy.atleast_1d(axes).ravel()
    z_fine = numpy.linspace(-3.0, 3.0, 50)

    for ax, R_bin in zip(axes, R_bins):
        group = cross_term_Rz_table[cross_term_Rz_table["R_bin"].astype(float) == R_bin]
        group = group.sort_values("Z_bin")
        z = group["Z_bin"].to_numpy(dtype=float)
        mean_cross_term = group["mean_cross_term"].to_numpy(dtype=float)
        N_stars = group["N_stars"].to_numpy(dtype=float)

        ax.axhline(0, color="gray", linewidth=0.8)
        ax.axvline(0, color="gray", linewidth=0.8, linestyle=":")
        ax.scatter(z, mean_cross_term, s=numpy.clip(numpy.sqrt(N_stars) / 2, 10, 80),
                   color="tab:blue", edgecolor="white", zorder=3)

        # The same straight line as in vertical_gradient_crossTerm()
        if len(z) >= 3:
            coeffs = numpy.polyfit(z, mean_cross_term, deg=1, w=numpy.sqrt(N_stars))
            ax.plot(z_fine, numpy.polyval(coeffs, z_fine), "--", color="tab:orange", linewidth=1.8)
            slope_text = f"slope = {coeffs[0]:.1f}"
        else:
            slope_text = "too few z bins"

        ax.set_title(f"R = {R_bin:.1f} kpc  (N = {int(N_stars.sum())})", fontsize=10)
        ax.text(0.03, 0.95, slope_text, transform=ax.transAxes, fontsize=9, va="top")
        ax.grid(True, linestyle="--", alpha=0.4)

    # Hide empty panels and label the axes
    for ax in axes[len(R_bins):]:
        ax.set_visible(False)
    for ax in axes[:len(R_bins)]:
        ax.set_xticks(numpy.arange(-3, 4, 1))
    fig.supxlabel("Galactocentric Height, $z$ [kpc]")
    fig.supylabel(r"$\langle V_R V_z \rangle$ [(km/s)$^2$]")
    fig.suptitle(r"Mean Cross Term $\langle V_R V_z \rangle$ against $z$ "
                 r"(points: measured, dashed line: linear fit)")
    fig.tight_layout()
    plt.show()

    # ---------- Figure 2: vertical gradient against R ----------
    gradient = vertical_gradient_table["vertical_gradient_crossTerm"].to_numpy(dtype=float)
    N_total = vertical_gradient_table["N_stars"].to_numpy(dtype=float)

    plt.figure(figsize=(10, 5))
    plt.axhline(0, color="gray", linewidth=0.8)
    plt.plot(R_bins, gradient, color="tab:blue", linewidth=1.5, alpha=0.6)
    plt.scatter(R_bins, gradient, s=numpy.clip(numpy.sqrt(N_total) / 2, 20, 120),
                color="tab:blue", edgecolor="white", zorder=3)
    plt.xticks(numpy.arange(numpy.floor(R_bins.min()), numpy.ceil(R_bins.max()) + 1, 1))
    plt.xlabel("Galactocentric Radius, $R$ [kpc]")
    plt.ylabel(r"$\partial \langle V_R V_z \rangle / \partial z$ [(km/s)$^2$/kpc]")
    plt.title("Vertical Gradient of the Cross Term (marker size grows with the number of stars)")
    plt.grid(True, linestyle="--", alpha=0.5)
    plt.tight_layout()
    plt.show()


# 1f. Output
def jeans_components_table(second_order_velocity_moments_table,
                      radial_gradient_table,
                      vertical_gradient_table):
    """
    Collect all values from Section 3 that are used in the Jeans equation
    into one table (one row per radial bin).
    """
    # R_bin is categorical in the moment tables and float in the vertical-gradient
    # table, so it is converted to float everywhere before merging
    second_order = second_order_velocity_moments_table.assign(
        R_bin=second_order_velocity_moments_table["R_bin"].astype(float))
    radial = radial_gradient_table.assign(
        R_bin=radial_gradient_table["R_bin"].astype(float))
    vertical = vertical_gradient_table.assign(
        R_bin=vertical_gradient_table["R_bin"].astype(float))

    # Merging the tables by R_bin
    jeans_equation_term_table = (
        second_order[["R_bin", "N_stars",
                      "mean_azimuthal_velocity_squared",
                      "mean_radial_velocity_squared"]]
        .merge(radial[["R_bin", "dVR2_dR"]],
               on="R_bin", how="inner", validate="one_to_one")
        .merge(vertical[["R_bin", "vertical_gradient_crossTerm"]],
               on="R_bin", how="inner", validate="one_to_one")
    )

    display_with_units(jeans_equation_term_table)
    return jeans_equation_term_table
