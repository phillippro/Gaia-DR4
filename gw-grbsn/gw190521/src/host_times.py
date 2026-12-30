"""Thermal r limits at a given crossing time and transverse speed, using only Python.

Default output is CSV on stdout. In a flat geometry the velocity in the lens
plane per unit proper lens time gives R_E,s = v t_E /
[(1+z_s)(1-D_ls/D_s)]. The second convention uses R_E,s = v t_E in
the host approximation, as in Figure 4 of Cazzolla et al. (2026).
Use the signed time errors as endpoints only, not as probability statements.
"""
import argparse
import csv
import math
import sys

import limit

# Crossing times in observed days, with lower and upper edge of the quoted
# marginal interval. These are the non-parallax fits in Table 2 and the
# timescale sensitivity experiment using Table 3 of Cazzolla et al. (2026),
# doi:10.3390/universe12020030. The latter uses the time only, without
# asserting annual parallax is measured or consistent with a host lens.
MODELS = {
    'PSPL': (19.6, 23.9, 33.9),
    'FSPL': (20.2, 25.7, 36.7),
    'USBL': (363.2, 380.2, 389.1),
    'PSPL_pi_time': (20., 28., 42.),
    'FSPL_pi_time': (19., 29., 47.),
    'USBL_pi_time': (18.2, 21.9, 25.7),
}
RADII = (0.00002, 0.00026, 0.00206)
SEPARATIONS = (5., 20., 100.)
CONVENTIONS = ('proper_speed', 'paper_approximation')


def samples(speed=300., luminosity=1e48):
    if not (math.isfinite(speed) and speed > 0):
        raise ValueError('A finite positive transverse speed is required.')
    delta = limit.measure()['contrast_ujy']
    ref = limit.calculate(delta, lum_erg_s=luminosity)
    z = ref['z']
    ds = ref['Ds_Mpc'] * 1000.
    for key, times in MODELS.items():
        for radius in (RADII if key == 'USBL' else (None,)):
            if radius is not None:
                coeff = limit.binary_caps(ref, radius)['compact_source_wide_binary']
                bound, label = coeff['flux_bound_ujy'], 'wide_disk'
            elif key == 'USBL_pi_time':
                coeff = limit.binary_caps(ref)['all_mass_ratios_and_separations']
                bound, label = coeff['flux_bound_ujy'], 'all_binary'
            else:
                # Allow any thermal map, even for the finite-source fit.
                bound, label = ref['flux_bound_ujy'], 'single'
            for stage, t in zip(('lower', 'central', 'upper'), times):
                for convention in CONVENTIONS:
                    for dls in SEPARATIONS:
                        factor = (1. + z) * (1. - dls / ds) if convention == 'proper_speed' else 1.
                        radius_cm = speed * 1e5 * t * 86400. / factor
                        scale = radius_cm / ref['Einstein_source_cm']
                        flux = bound * scale**1.5
                        # Solve for M D_s/D_l, which is approximately M within the host.
                        scaled_mass = (radius_cm / 100.)**2 * limit.C**2 / (
                            4. * limit.GM_SUN * dls * 1000. * limit.PC)
                        yield dict(model=key, lens_bound=label, t_choice=stage, tE_days=t,
                                   rho_max=radius, convention=convention, speed_kms=speed,
                                   Dls_kpc=dls, Liso_erg_s=luminosity, RE_source_cm=radius_cm,
                                   M_Ds_over_Dl_solar=scaled_mass, cap_ujy=flux,
                                   min_speed_kms=speed * (delta / flux)**(2./3),
                                   min_Liso_erg_s=luminosity * (delta / flux)**4)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--speed-kms', type=float, default=300.)
    p.add_argument('--lum-erg-s', type=float, default=1e48)
    args = p.parse_args()
    rows = list(samples(args.speed_kms, args.lum_erg_s))
    out = csv.DictWriter(sys.stdout, list(rows[0]), lineterminator='\n')
    out.writeheader()
    for row in rows:
        out.writerow({k: format(v, '.12g') if isinstance(v, float) else v for k, v in row.items()})


if __name__ == '__main__':
    main()
