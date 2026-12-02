"""
End-to-end validation of the pipeline using synthetic data with a KNOWN
ground-truth rotation curve. This doesn't touch Gaia/SDSS at all -- it
only tests that kinematics.py + rotation_curve.py + mass_models.py
correctly recover a rotation curve you put in by hand. Run this first,
before pointing the pipeline at real data, so you know any weirdness
in your real results is astrophysics and not a bug.
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import astropy.units as u
import astropy.coordinates as coord

from mw_dynamics.kinematics import get_galactocentric_frame, galactocentric_cylindrical_velocities
from mw_dynamics.rotation_curve import bin_rotation_curve
from mw_dynamics import mass_models

rng = np.random.default_rng(42)
FRAME = get_galactocentric_frame()


def make_synthetic_population(n_stars, v_law, sigma_v=18.0, r_range=(4, 27)):
    """
    v_law: function R_kpc -> true circular velocity [km/s]
    sigma_v: isotropic velocity dispersion added to each component [km/s],
             a crude stand-in for real stellar orbits not being perfectly
             circular.
    """
    R = rng.uniform(*r_range, n_stars)
    phi = rng.uniform(0, 2 * np.pi, n_stars)
    z = rng.normal(0, 0.3, n_stars)  # thin-disk-ish scatter, kpc

    x = R * np.cos(phi)
    y = R * np.sin(phi)

    V_true = v_law(R)
    # circular velocity -> (vx, vy) in the literature convention means
    # v_phi_math = -V_true (see kinematics.py docstring)
    v_phi_math = -V_true
    vx = -v_phi_math * np.sin(phi) + rng.normal(0, sigma_v, n_stars)
    vy = v_phi_math * np.cos(phi) + rng.normal(0, sigma_v, n_stars)
    vz = rng.normal(0, sigma_v * 0.5, n_stars)

    galcen = coord.SkyCoord(
        x=x * u.kpc, y=y * u.kpc, z=z * u.kpc,
        v_x=vx * u.km / u.s, v_y=vy * u.km / u.s, v_z=vz * u.km / u.s,
        frame=FRAME, representation_type="cartesian",
    )
    # forward-model to observables, exactly like a real survey would measure
    icrs = galcen.transform_to("icrs")
    return icrs


def recover_rotation_curve(icrs):
    galcen_recovered = icrs.transform_to(FRAME)
    kin = galactocentric_cylindrical_velocities(galcen_recovered)
    return bin_rotation_curve(kin["R_kpc"], kin["v_circ_kms"])


if __name__ == "__main__":
    scenarios = {
        "flat": lambda R: mass_models.v_circ_flat(R, V0_kms=230.0),
        "keplerian_decline": lambda R: np.where(
            R < 19,
            230.0,
            mass_models.v_circ_keplerian_falloff(R, V_ref_kms=230.0, R_ref_kpc=19.0),
        ),
    }

    print(f"{'scenario':<20}{'R (kpc)':>10}{'V_c true':>12}{'V_c recovered':>16}{'N stars':>10}")
    all_ok = True
    for name, law in scenarios.items():
        icrs = make_synthetic_population(n_stars=20000, v_law=law)
        curve = recover_rotation_curve(icrs)
        for R, Vrec, Verr, N in zip(curve["R_bin_centers"], curve["V_c"],
                                     curve["V_c_err"], curve["N_stars"]):
            Vtrue = float(law(np.array([R]))[0])
            ok = abs(Vrec - Vtrue) < 5 * max(Verr, 0.5)  # within 5-sigma incl. floor
            all_ok &= ok
            flag = "" if ok else "  <-- MISMATCH"
            print(f"{name:<20}{R:>10.1f}{Vtrue:>12.1f}{Vrec:>10.1f} +/- {Verr:<5.1f}{N:>10d}{flag}")
        print()

    print("ALL SCENARIOS RECOVERED CORRECTLY" if all_ok else "*** VALIDATION FAILED ***")
    assert all_ok
