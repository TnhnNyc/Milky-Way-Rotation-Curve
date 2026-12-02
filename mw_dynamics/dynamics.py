import numpy
import matplotlib.pyplot as plt

def fit_polynomial_derivative(x, y, weights, degree, min_points=None,
                              eval_at=None):

    x = numpy.asarray(x, dtype=float)
    y = numpy.asarray(y, dtype=float)
    weights = numpy.asarray(weights, dtype=float)

    if eval_at is None:
        eval_at = x

    eval_at = numpy.asarray(eval_at, dtype=float)

    if min_points is None:
        min_points = degree + 2

    # Control whether there is Nan or inf or -inf expression; output: True/False 
    finite = numpy.isfinite(x) & numpy.isfinite(y) & numpy.isfinite(weights) & (weights > 0)

    if finite.sum()< min_points:
        NaN = numpy.full(eval_at.shape, numpy.nan, dtype=float)
        return NaN, NaN

    # Fit weighted polynomial and calculate analytics derivative
    coeffs = numpy.polyfit(x[finite], y[finite], deg=degree, w=weights[finite])
    poly_equation = numpy.poly1d(coeffs)
    d_poly_equation = poly_equation.deriv()

    print("---Fitting Polynomial---\n", poly_equation)
    print("\n---Analytics Derivative---", d_poly_equation)

    return poly_equation(eval_at), d_poly_equation(eval_at)


def local_linear_derivative(x, y, weights):
    """
    In each bin, a weighted straight line is fitted to that bin and its two
    neighbours; the slope is the derivative. The first and last bins use only
    one neighbour. Returns the fitted values and the slopes.
    """
    y_smooth = numpy.full_like(x, numpy.nan)
    slope = numpy.full_like(x, numpy.nan)
    for i in range(len(x)):
        window = slice(max(i - 1, 0), min(i + 2, len(x)))
        coeffs = numpy.polyfit(x[window], y[window], deg=1, w=weights[window])
        slope[i] = coeffs[0]
        y_smooth[i] = numpy.polyval(coeffs, x[i])
    return y_smooth, slope


def shifted_bins_derivative(centers, x_star, y_star, width=1.0):
    """
    For each bin centre, the stars are regrouped into [center-width, center) and
    [center, center+width). The derivative is the difference of the mean y values
    divided by the difference of the mean x values of the two groups.
    NaN is returned only if one of the groups has no stars.
    """
    x_star = numpy.asarray(x_star, dtype=float)
    y_star = numpy.asarray(y_star, dtype=float)
    slope = numpy.full(len(centers), numpy.nan)
    for i, center in enumerate(centers):
        left = (x_star >= center - width) & (x_star < center)
        right = (x_star >= center) & (x_star < center + width)
        if not left.any() or not right.any():
            continue
        slope[i] = ((y_star[right].mean() - y_star[left].mean())
                    / (x_star[right].mean() - x_star[left].mean()))
    return slope


# ======================================================================
#  Radial Gradient Methods: Labels and Plots
# ======================================================================

GRADIENT_METHODS = ("parabola", "local_linear", "shifted_bins")
GRADIENT_METHOD_LABELS = {
    "parabola": "Parabola (one global fit)",
    "local_linear": "Local linear fit (3 neighbouring bins)",
    "shifted_bins": "Shifted bins ([R-1, R) and [R, R+1))",
}
GRADIENT_METHOD_COLORS = {"parabola": "tab:orange", "local_linear": "tab:green",
                          "shifted_bins": "tab:purple"}


def plot_radial_gradient_fit(second_order_velocity_moments_table, radial_gradient_table):
    """
    Plot the measured <V_R^2> values (Section 3.3) together with the gradient
    found in radial_gradient(). At each bin, a short line with the slope
    d<V_R^2>/dR is drawn (tangent line), so the gradient can be checked by eye.
    For the parabola method, the fitted parabola and the residuals are also shown.
    """
    method = radial_gradient_table.attrs.get("method", "parabola")
    color = GRADIENT_METHOD_COLORS[method]
    R = radial_gradient_table["R_bin"].to_numpy(dtype=float)
    VR2_measured = second_order_velocity_moments_table["mean_radial_velocity_squared"].to_numpy(dtype=float)
    VR2_smooth = radial_gradient_table["mean_VR2_smooth"].to_numpy(dtype=float)
    dVR2_dR = radial_gradient_table["dVR2_dR"].to_numpy(dtype=float)
    N_stars = radial_gradient_table["N_stars"].to_numpy(dtype=float)

    plt.figure(figsize=(10, 5.5))

    if method == "parabola":
        # The same parabola as in radial_gradient(), evaluated on a fine grid
        coeffs = numpy.polyfit(R, VR2_measured, deg=2, w=numpy.sqrt(N_stars))
        R_fine = numpy.linspace(R.min() - 0.5, R.max() + 0.5, 300)
        plt.vlines(R, VR2_smooth, VR2_measured, color="gray", linewidth=1.5, label="fit_residual")
        plt.plot(R_fine, numpy.polyval(coeffs, R_fine), "--", color=color, linewidth=2,
                 label="Parabola fit (mean_VR2_smooth)")

    # Tangent lines: slope = d<V_R^2>/dR, drawn over +/- 0.4 kpc around each bin
    for k in range(len(R)):
        if numpy.isfinite(dVR2_dR[k]):
            dR = numpy.array([-0.4, 0.4])
            plt.plot(R[k] + dR, VR2_smooth[k] + dVR2_dR[k] * dR, "-", color=color,
                     linewidth=2.5, alpha=0.8, label="Local slope" if k == 0 else None)

    # Measured values (marker size grows with the number of stars)
    plt.scatter(R, VR2_measured, s=numpy.clip(numpy.sqrt(N_stars) / 2, 20, 120), color="tab:blue",
                edgecolor="white", zorder=3, label=r"Measured $\langle V_R^2 \rangle$")

    plt.xticks(numpy.arange(numpy.floor(R.min()), numpy.ceil(R.max()) + 1, 1))
    plt.xlabel("Galactocentric Radius, $R$ [kpc]")
    plt.ylabel(r"$\langle V_R^2 \rangle$ [(km/s)$^2$]")
    plt.title(r"Measured $\langle V_R^2 \rangle$ and its Radial Gradient - "
              + GRADIENT_METHOD_LABELS[method])
    plt.grid(True, linestyle="--", alpha=0.5)
    plt.legend()
    plt.tight_layout()
    plt.show()
