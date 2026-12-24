"""Plot the conditional Tau Ceti experiment. Purely local data products."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, MultipleLocator, NullLocator
import numpy as np
import pandas as pd
from imaging import DEST, SCENARIOS, reflected

INK, SLATE, GRID = '#122D40', '#445C6C', '#DEE6E9'
SEA, SKY, RUST = '#007C80', '#365FAD', '#AB431C'
PALE, WHITE = '#E5F4F0', '#FFFFFF'


def read(key):
    return pd.read_csv(DEST/(key+'.tsv'), sep='\t')


def plot():
    ref = read('nominal').iloc[0]
    fc = read('forecast').query('year >= 2027 and year <= 2043')
    model = read('reflected').set_index('scenario')
    a, rho = ref.axis_au, ref.rho_max
    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':11, 'text.color':INK,
                         'axes.labelcolor':SLATE, 'xtick.color':SLATE, 'ytick.color':SLATE,
                         'axes.spines.right':False, 'axes.spines.left':False,
                         'axes.spines.top':False, 'axes.spines.bottom':False})
    fig = plt.figure(figsize=(14.5, 8.2), facecolor=WHITE)
    left = fig.add_axes([.079, .274, .379, .463])
    right = fig.add_axes([.569, .274, .398, .463])
    fig.text(.046, .941, 'τ CETI    /    CONDITIONAL FORECAST', color=SEA, fontsize=11, weight='bold')
    fig.text(.046, .879, 'A 16-year planet would be widely separated and very faint',
             fontsize=23, weight='bold')
    fig.text(.046, .836, 'The candidate is unconfirmed. These estimates assume circular motion and reflected light from a diffuse sphere.',
             fontsize=12, color=SLATE)
    for x in (left, right):
        x.tick_params(length=0, pad=7)
        x.set_axisbelow(True)
        x.grid(axis='y', which='major', color=GRID, linewidth=.85)
    left.set_title('Published limit and model brightness', fontsize=14, weight='bold', loc='left', pad=14)
    left.set_yscale('log')
    left.set_xlim(.03, 1.8)
    left.set_ylim(1.e-12, 3.e-7)
    left.set_yticks(10.**np.arange(-12,-6))
    left.yaxis.set_minor_locator(NullLocator())
    left.set_xticks([.2,.5,.8,1.1,1.4,1.7])
    left.set_xlabel('Projected separation (arcsec)', labelpad=10)
    left.set_ylabel('Planet / star flux ratio', labelpad=10)
    mu = np.cos(np.linspace(0., np.pi, 600))
    sep = rho*np.sqrt(1.-mu**2)
    red = reflected(mu, a, *SCENARIOS['neptune_r'])
    left.plot(sep, red, color=SEA, lw=2.9)
    left.scatter([rho], [model.loc['neptune_r','quadrature']], s=59, color=SEA, zorder=4, edgecolor='white')
    limit = 10.**(-.4*18.2)
    left.scatter([1.5], [limit], s=72, marker='v', color=RUST, zorder=4)
    left.text(.075, 4.6e-8, 'VLT / SPHERE at 1.5″', color=RUST, weight='bold')
    left.text(.075, 2.05e-8, '5σ limit on τ Ceti', color=SLATE, size=10)
    left.plot([.88,1.46], [limit,limit], color=RUST, lw=1.1, ls=':')
    left.annotate('', xy=(1.61, limit), xytext=(1.61, model.loc['neptune_r','quadrature']*1.3),
                  arrowprops=dict(arrowstyle='<->', color=SLATE, lw=1.2))
    left.text(1.55, 2.2e-9, '≈690×', ha='right', va='center', weight='bold', fontsize=12,
              bbox=dict(facecolor=WHITE, edgecolor='none', pad=1.5))
    left.text(.075, 4.e-10, 'Neptune analogue in red light', color=SEA, weight='bold', fontsize=10.5)
    left.text(.075, 1.26e-10, 'Gibbous', color=SEA)
    left.text(.85, 1.7e-11, 'Crescent', color=SEA, ha='center')
    left.text(1.76, 3.2e-12, 'At quadrature', ha='right', color=SLATE, size=10)
    left.text(1.76, 1.6e-12, '1.61″   •   7.6 × 10⁻¹¹', ha='right', color=INK, size=11, weight='bold')
    right.set_title('Orbits passing an ideal visible-light test', fontsize=14, weight='bold', loc='left', pad=14)
    right.set_xlim(2027., 2043.)
    right.set_ylim(0., 1.)
    right.set_xticks(np.arange(2027., 2043.1, 4.))
    right.set_xlabel('Observation year', labelpad=10)
    right.set_ylabel('Weighted fraction of orbits', labelpad=10)
    right.yaxis.set_major_locator(MultipleLocator(.2))
    right.yaxis.set_major_formatter(PercentFormatter(1., decimals=0))
    right.axvspan(2033, 2037, color=PALE, zorder=0)
    right.text(2035, .93, '2033–37', weight='bold', color=SEA, ha='center')
    for key, c, style in [('neptune_200', SEA, '-'), ('neptune_144', SKY, '-'),
                          ('sub_neptune_200', RUST, '--')]:
        right.plot(fc.year.to_numpy(), fc[key].to_numpy(), color=c, lw=2.6, ls=style)
        z = fc.loc[fc.year==2035., key].item()
        right.scatter([2035.], [z], s=38, color=c, zorder=4, edgecolor=WHITE)
        right.text(2035.48, z+.022, f'{z:.0%}', weight='bold', color=c,
                   bbox=dict(facecolor=WHITE, edgecolor='none', pad=1.3, alpha=.92))
    handles = [Line2D([0], [0], color=c, ls=ls, lw=2.6, label=label)
               for c, ls, label in [(SEA, '-', 'Neptune   ·   2.0″ field radius'),
                                    (SKY, '-', 'Neptune   ·   1.44″'),
                                    (RUST, '--', '3 Earth radii   ·   2.0″')]]
    fig.legend(handles=handles, ncol=3, loc='center', bbox_to_anchor=(.537, .159),
               frameon=False, fontsize=10.5, columnspacing=3.)
    fig.add_artist(Line2D([.046,.965], [.124,.124], transform=fig.transFigure, color=GRID))
    fig.text(.046, .086, 'Left    The model uses Sloan r′ as a proxy for the SPHERE red filter. The published limit is from Hunziker et al. (2020), Table 2.',
             color=SLATE, size=10)
    fig.text(.046, .055, 'Right   Assumes contrast ≥ 10⁻¹⁰ and separation ≥ 0.1″. Geometric albedos are 0.442 and 0.30. The test omits telescope noise and exposure time.',
             color=SLATE, size=10)
    fig.text(.046, .024, 'The forecast weights 12–20 year orbits with the radial velocities and calibrated Hipparcos–Gaia data. The fractions describe these models only.',
             color=SLATE, size=10)
    fig.savefig(DEST/'imaging.png', dpi=180, facecolor=WHITE)
    plt.close(fig)


if __name__ == '__main__':
    plot()
