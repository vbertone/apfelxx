import numpy as np
import matplotlib.pyplot as pl

pl.rc('text', usetex=True)
pl.rc('text.latex', preamble=r'\usepackage{lmodern}')
pl.rc('font', family='serif', size=10)
pl.rc('axes', edgecolor='#bbbbbb', axisbelow=True)
pl.rc('legend', frameon=True, framealpha=1, edgecolor='white', fontsize=9)
pl.rc('lines', linewidth=1.6)

blue, orange, green, purple, grey = '#257de0', '#f47230', '#00a383', '#8a5cd6', '#666666'

def style(ax):
    ax.grid(axis='y', color='#e6e6e6')
    ax.tick_params(length=0)
    for s in ['top', 'right', 'left']:
        ax.spines[s].set_visible(False)

qT, m0, m1, m1mat, m1evo, n0, n1, n5, l3, l10, l33, l100 = np.loadtxt('MassiveDY.dat', unpack=True)
diff = lambda x, y: 100 * ( x / y - 1 )

# Spectrum and relative effect of the masses
fig, (ax, bx) = pl.subplots(2, 1, figsize=(5.6, 4.7), sharex=True, gridspec_kw={'hspace': 0.12})
style(ax)
ax.plot(qT, m0, color=blue, label='Massless')
ax.plot(qT, m1, color=orange, ls=(0, (4, 2.5)), label='Massive')
ax.set_ylabel(r'$d\sigma/dQ\,dy\,dq_T$ [pb/GeV$^2$]')
ax.set_ylim(0, 3.3)
ax.legend(loc='upper right')
style(bx)
bx.axhline(0, color=grey, lw=1, ls='--')
bx.plot(qT, diff(m1mat, m0), color=purple, label='Matching only')
bx.plot(qT, diff(m1evo, m0), color=green, label='Collins-Soper kernel only')
bx.plot(qT, diff(m1, m0), color=orange, label='Full')
bx.set_ylabel(r'Massive / massless $-$ 1 [\%]')
bx.set_xlabel(r'$q_T$ [GeV]')
bx.set_xlim(0, 30)
bx.set_ylim(-4, 2.5)
bx.legend(loc='lower center')
fig.align_ylabels()
fig.savefig('MassiveDY.pdf', bbox_inches='tight')

# Massless and massive against nf = 5, in bT and qT space
bT, mub, L0, L1, L5 = np.loadtxt('MassiveDYLumi.dat', unpack=True)
fig, (ax, bx) = pl.subplots(1, 2, figsize=(6.6, 2.9), gridspec_kw={'wspace': 0.2})
style(ax)
ax.axhline(0, color=grey, lw=1, ls='--')
seg = np.split(np.arange(len(mub)), [np.sum(mub > 4.5), np.sum(mub > np.sqrt(2))])
for i, s in enumerate(seg):
    ax.plot(mub[s], diff(L0[s], L5[s]), color=blue, label='Massless' if i == 0 else None)
ax.plot(mub, diff(L1, L5), color=orange, label='Massive')
for m, l in [(np.sqrt(2), r'$m_c$'), (4.5, r'$m_b$')]:
    ax.axvline(m, color=grey, lw=0.8, ls=':')
    ax.text(m * 1.05, -25.5, l, color=grey, ha='right')
ax.set_xscale('log')
ax.set_xlim(20, 1)
ax.set_xticks([20, 10, 5, 2, 1], ['20', '10', '5', '2', '1'])
ax.minorticks_off()
ax.set_xlabel(r'$\mu_b=b_0/b_T$ [GeV]')
ax.set_ylabel(r'Difference from $n_f=5$ [\%]')
ax.set_title('Luminosity in $b_T$ space', fontsize=10)
ax.set_ylim(-27, 1)
ax.legend(loc='center left', bbox_to_anchor=(0, 0.45))
style(bx)
bx.axhline(0, color=grey, lw=1, ls='--')
bx.plot(qT, diff(n0, n5), color=blue)
bx.plot(qT, diff(n1, n5), color=orange)
bx.set_xlim(0, 30)
bx.set_ylim(-10, 0.4)
bx.set_xlabel(r'$q_T$ [GeV]')
bx.set_title('Cross section in $q_T$ space', fontsize=10)
fig.savefig('MassiveDYThresholds.pdf', bbox_inches='tight')

# Small-mass limit
fig, ax = pl.subplots(figsize=(5.6, 2.8))
style(ax)
ax.axhline(0, color=grey, lw=1, ls='--')
for y, c, l in [(l3, '#f7b08a', r'$m_c=0.42$, $m_b=1.35$ GeV'), (l10, '#f47230', r'$m_c=0.14$, $m_b=0.45$ GeV'),
                (l33, '#b34a14', r'$m_c=0.042$, $m_b=0.135$ GeV'), (l100, '#5f2608', r'$m_c=0.014$, $m_b=0.045$ GeV')]:
    ax.plot(qT, diff(y, n5), color=c, label=l)
ax.set_xlim(0, 30)
ax.set_ylim(-1, 0.5)
ax.set_xlabel(r'$q_T$ [GeV]')
ax.set_ylabel(r'Massive / massless$|_{n_f=5}$ $-$ 1 [\%]')
ax.legend(loc='lower right')
fig.savefig('MassiveDYLimit.pdf', bbox_inches='tight')
