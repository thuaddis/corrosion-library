"""Validate the Bayesian network (data/bn-model.js) against published results in the database.

Usage: python3 tools/validate_bn.py      (run build_db.py and build_bn.py first)
Writes data/bn-validation.js (window.BNV) and prints a summary.

Tests
  1. NBS burial sites (Denison & Hobbs 1934): 35 sites with measured 10-year pitting rates and
     resistivity, pH and soil type. Site-by-site: predicted vs measured.
  2. EPRI Table 5-3: average pitting rate by resistivity band. Network given resistivity only.
  3. EPRI Table 5-2: 80% upper-confidence rate by soil type. Network 80th percentile given soil type.
  4. Bacteria: lab rate ratios with vs without bacteria vs the network's ratio.
  5. DNV 2009 dig sites and GTI 2010 ECDA dig sites: LPR general rates on soil samples. Ranking only,
     because LPR general rates are 5-20x below pitting rates.
"""
import json, math, re, statistics, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
load = lambda f: json.loads((ROOT / 'data' / f).read_text().split('=', 1)[1].rstrip().rstrip(';'))
M, D = load('bn-model.js'), load('corrosion-db.js')
T = {(k, t['id']): t for k, v in D['tables'].items() for t in v}
N = M['nodes']; ID = {n['id']: i for i, n in enumerate(N)}; size = [len(n['states']) for n in N]
RM = M['rate_model']; EDGES = [0.05, 0.15, 0.4]
Phi = lambda z: 0.5 * (1 + math.erf(z / math.sqrt(2)))


def num(v):
    if isinstance(v, (int, float)): return float(v)
    m = re.match(r'^\s*[<>]?\s*([\d.,]+)', str(v or ''))
    return float(m.group(1).replace(',', '')) if m else None


def row(n, st):
    k = 0
    for p in n['parents']: k = k * size[ID[p]] + st[ID[p]]
    return n['cpt'][k]['v']


def infer(ev):
    """Exact posterior over (agg, mic, soil) and over the rate bands, by enumeration."""
    post = {}; bands = [0.0] * 4; Z = 0.0; st = [0] * len(N)
    def rec(d, w):
        nonlocal Z
        if d == len(N) - 1:  # rate node is last: keep the continuous parents
            key = (st[ID['agg']], st[ID['mic']], st[ID['soil']])
            r = row(N[-1], st)
            e = ev.get('rate')
            ww = w * (r[e] if e is not None else 1)
            if not ww: return
            post[key] = post.get(key, 0) + ww; Z += ww
            for k in range(4): bands[k] += w * r[k] if e is None else (ww if k == e else 0)
            return
        n = N[d]; r = row(n, st); e = ev.get(n['id'])
        for s, p in enumerate(r):
            if (e is not None and (s not in e if isinstance(e, (list, tuple)) else e != s)) or not p: continue
            st[d] = s; rec(d + 1, w * p)
    rec(0, 1.0)
    return {k: v / Z for k, v in post.items()}, [b / Z for b in bands]


def mix(post):
    """Lognormal mixture: (median_i, weight) pairs."""
    return [(RM['base'] * RM['f_agg'][a] * RM['f_mic'][m] * RM['f_soil'][t], w) for (a, m, t), w in post.items()]


def quant(post, q):
    mx = mix(post); lo, hi = 1e-4, 20
    for _ in range(70):
        mid = math.sqrt(lo * hi)
        c = sum(w * Phi(math.log(mid / med) / RM['sigma']) for med, w in mx)
        lo, hi = (mid, hi) if c < q else (lo, mid)
    return mid


def mean(post):
    return sum(w * med * math.exp(RM['sigma'] ** 2 / 2) for med, w in mix(post))


def ranks(x):
    o = sorted(range(len(x)), key=lambda i: x[i]); r = [0] * len(x); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and x[o[j + 1]] == x[o[i]]: j += 1
        for k in range(i, j + 1): r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def pearson(a, b):
    ma, mb = statistics.mean(a), statistics.mean(b)
    sab = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    return sab / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))


spearman = lambda a, b: pearson(ranks(a), ranks(b))


def spearman_p(rs, n, iters=20000):
    """One-sided permutation p-value for a positive rank correlation."""
    import random
    random.seed(7); r = list(range(n)); base = list(range(n)); hit = 0
    for _ in range(iters):
        random.shuffle(r)
        if pearson(base, r) >= rs - 1e-12: hit += 1
    return (hit + 1) / (iters + 1)


rb = lambda x: 0 if x < 1000 else 1 if x < 5000 else 2 if x < 12000 else 3
pb = lambda x: 0 if x < 5.5 else 1 if x <= 8.5 else 2
sb = lambda x: 0 if x < 150 else 1 if x <= 1500 else 2
band = lambda x: 0 if x < EDGES[0] else 1 if x < EDGES[1] else 2 if x < EDGES[2] else 3
prior_post, prior_bands = infer({})


def rps(p, o):
    """Ranked probability score (lower is better)."""
    cp = co = s = 0
    for k in range(3):
        cp += p[k]; co += 1 if o == k else 0; s += (cp - co) ** 2
    return s / 3


def soil_class(name):
    s = name.lower()
    if any(w in s for w in ('muck', 'peat', 'marsh')): return 3
    if 'clay' in s: return 2
    if 'gravel' in s or ('sand' in s and 'loam' not in s): return 0
    return 1


out = {}

# ---------- 1. NBS sites ----------
A = T[('Site datasets', 'A')]
sites = []
for r in A['rows']:
    obs = num(r[10])
    if not obs: continue
    ev = {'rho': rb(num(r[9])), 'ph': pb(num(r[7])), 'soil': soil_class(r[1])}
    post, bands = infer(ev)
    sites.append({'name': r[1], 'loc': r[3], 'rho': num(r[9]), 'ph': num(r[7]), 'soil': N[ID['soil']]['states'][ev['soil']],
                  'obs': round(obs, 4), 'med': round(quant(post, .5), 4), 'p10': round(quant(post, .1), 4), 'p90': round(quant(post, .9), 4),
                  'mean': round(mean(post), 4), 'bands': [round(b, 4) for b in bands]})
obs = [s['obs'] for s in sites]; med = [s['med'] for s in sites]
rs = spearman(med, obs)
inpi = sum(s['p10'] <= s['obs'] <= s['p90'] for s in sites)
acc = sum(s['bands'].index(max(s['bands'])) == band(s['obs']) for s in sites)
acc0 = sum(prior_bands.index(max(prior_bands)) == band(o) for o in obs)
rps_m = statistics.mean(rps(s['bands'], band(s['obs'])) for s in sites)
rps_0 = statistics.mean(rps(prior_bands, band(o)) for o in obs)
gm = math.exp(statistics.mean(math.log(s['med'] / s['obs']) for s in sites))
fac2 = sum(0.5 <= s['med'] / s['obs'] <= 2 for s in sites)
# single-input comparisons: how much each input alone ranks the sites
single = {}
for key, f in [('rho', lambda s: s['rho']), ('ph', lambda s: s['ph'])]:
    single[key] = round(spearman([-f(s) for s in sites], obs), 3)
out['nbs'] = {'n': len(sites), 'spearman': round(rs, 3), 'p': round(spearman_p(rs, len(sites)), 4), 'log_r': round(pearson([math.log(x) for x in med], [math.log(x) for x in obs]), 3),
              'in80': inpi, 'band_acc': acc, 'band_acc_prior': acc0, 'rps': round(rps_m, 4), 'rps_prior': round(rps_0, 4),
              'skill': round(1 - rps_m / rps_0, 3), 'bias': round(gm, 3), 'within2': fac2,
              'obs_max': max(obs), 'p_ge04_mean': round(statistics.mean(s['bands'][3] for s in sites), 3), 'single': single, 'sites': sites,
              'note': 'Base median of the rate node was calibrated to the median of these same sites, so overall level (bias) is not an independent test; ranking, interval coverage and band skill are.'}

# ---------- 2. EPRI Table 5-3, by resistivity ----------
rates = D['rates']['rows']
res = []
for k, cond in enumerate(['<1,000 ohm-cm', '1,000–5,000 ohm-cm', '5,000–12,000 ohm-cm', '>12,000 ohm-cm']):
    r = next(x for x in rates if x['Factor'] == 'Soil resistivity' and x['Condition'] == cond)
    post, _ = infer({'rho': k})
    res.append({'cond': cond, 'pub_avg': r['Pitting rate avg (mm/yr)'], 'pub_min': r['Pitting rate min (mm/yr)'], 'pub_max': r['Pitting rate max (mm/yr)'],
                'bn_med': round(quant(post, .5), 4), 'bn_mean': round(mean(post), 4)})
out['epri_rho'] = {'rows': res, 'ratio_pub': round(res[0]['pub_avg'] / res[3]['pub_avg'], 2), 'ratio_bn': round(res[0]['bn_med'] / res[3]['bn_med'], 2), 'src': 'EPRI 2012, Table 5-3 (from NBS field tests, Uhlig)'}

# ---------- 3. EPRI Table 5-2, 80% UCL by soil type ----------
ST = [('USDA clay', 'Clay', 2), ('USCS CH or OH (high-plasticity clay or organic soil)', 'CH/OH clay or organic', 3), ('USDA silt loam', 'Silt loam', 1),
      ('USDA sandy loam', 'Sandy loam', 1), ('USDA clay loam', 'Clay loam', 2), ('USDA loam', 'Loam', 1)]
st = []
for cond, lab, k in ST:
    r = next(x for x in rates if x['Factor'] == 'Soil type' and x['Condition'] == cond)
    post, _ = infer({'soil': k})
    st.append({'cond': lab, 'node': N[ID['soil']]['states'][k], 'pub_80': r['Other value (mm/yr)'], 'bn_80': round(quant(post, .8), 4), 'bn_med': round(quant(post, .5), 4)})
out['epri_soil'] = {'rows': st, 'spearman': round(spearman([x['bn_80'] for x in st], [x['pub_80'] for x in st]), 3), 'src': 'EPRI 2012, Table 5-2'}

# ---------- 4. bacteria ratio ----------
Bt = T[('MIC (bacteria)', 'B')]
pub = [num(r[3]) for r in Bt['rows'] if num(r[3])]
pa, _ = infer({'bact': 0}); pn, _ = infer({'bact': 1})
pw, _ = infer({'bact': 0, 'so4': 2, 'soil': 3}); pwn, _ = infer({'bact': 1, 'so4': 2, 'soil': 3})
out['mic'] = {'pub': [round(x, 2) for x in pub], 'pub_median': round(statistics.median(pub), 2), 'pub_n': len(pub),
              'bn_ratio_avg': round(quant(pa, .5) / quant(pn, .5), 2), 'bn_ratio_worst': round(quant(pw, .5) / quant(pwn, .5), 2),
              'src': 'MIC tab, table B (lab tests: Yin 2018, Cui 2021, Su 2019, Li 2001)'}

# ---------- 5. LPR dig-site rankings ----------
Bd = T[('Site datasets', 'B')]
dnv = []
for r in Bd['rows']:
    ev = {'rho': rb(num(r[3])), 'ph': pb(num(r[2]))}
    if num(r[12]) is not None: ev['so4'] = sb(num(r[12]))
    post, _ = infer(ev)
    dnv.append({'name': f"{r[0]}, {r[1]}", 'obs': round(num(r[6]), 4), 'med': round(quant(post, .5), 4)})
G = T[('Site datasets', 'G')]
digs = {}
for r in G['rows']:
    d = digs.setdefault(r[0], {'v': [], 'rho': num(r[7]), 'ph': num(r[8])}); d['v'].append(num(r[5]))
gti = []
for k, d in digs.items():
    if not d['rho'] or not d['ph']: continue
    post, _ = infer({'rho': rb(d['rho']), 'ph': pb(d['ph'])})
    gti.append({'name': f'Dig {k}', 'obs': round(statistics.mean(d['v']), 5), 'med': round(quant(post, .5), 4), 'rho': d['rho'], 'ph': d['ph']})
for key, L, src in [('dnv', dnv, 'DNV 2009 (PHMSA), Table 4'), ('gti', gti, 'GTI 2010 (PHMSA), Table A1')]:
    r_ = spearman([x['med'] for x in L], [x['obs'] for x in L])
    out[key] = {'n': len(L), 'spearman': round(r_, 3), 'p': round(spearman_p(r_, len(L)), 4), 'obs_median': round(statistics.median(x['obs'] for x in L), 4),
                'bn_median': round(statistics.median(x['med'] for x in L), 4), 'rows': L, 'src': src}

pits = [x for x in rates if x['Source'] == 'DNV_2009_Krajewski' and 'max pit' in x['Condition']]
out['dnv_pits'] = [{'cond': x['Condition'], 'obs': round(x['Pitting rate max (mm/yr)'], 4)} for x in pits]

# ---------- 6. every other published rate that can be matched to network inputs ----------
SO = {x['id']: x for x in D['sources']}
def R(f, c):
    return next(x for x in rates if x['Factor'] == f and x['Condition'].startswith(c))
def M_(x, key):
    return x[key]
pubs = []
def add(label, src, measure, value, ev, ev_txt, kind, stat='median', note=''):
    post, bands = infer(ev)
    q = {'median': .5, 'p80': .8, 'mean': None}[stat]
    pred = mean(post) if stat == 'mean' else quant(post, q)
    p10, p90 = quant(post, .1), quant(post, .9)
    lo, hi = (value if isinstance(value, (list, tuple)) else (value, value))
    if kind == 'pit':
        ok = 'match' if (lo <= pred * 1.5 and hi >= pred / 1.5) else ('model high' if pred > hi else 'model low')
    else:
        ok = 'model higher, as expected' if pred > hi else 'overlaps the model'
    pubs.append({'label': label, 'src': src, 'measure': measure, 'pub': [round(lo, 4), round(hi, 4)], 'ev': ev_txt, 'kind': kind, 'stat': stat,
                 'pred': round(pred, 4), 'p10': round(p10, 4), 'p90': round(p90, 4), 'verdict': ok, 'note': note})

nbs = R('All soils (NBS field test)', 'Open-hearth')
add('NBS field test, 44 US sites, ~12 yr', 'EPRI_2012_Daily', 'Average pitting rate', nbs['Pitting rate avg (mm/yr)'], {}, 'none (all soils)', 'pit')
bare = R('Bare steel, no CP', '348')
add('348 bare-steel coupon sets, no CP, up to 17 yr', 'EPRI_2012_Daily', 'Average pitting rate', bare['Pitting rate avg (mm/yr)'], {}, 'none (all soils)', 'pit', 'mean')
add('NACE SP0502 default pitting rate', 'EPRI_2012_Daily', '80% upper confidence pitting rate', 0.4, {}, 'none (all soils)', 'pit', 'p80')
for cond, ev, txt in [('ASME B31.8S: >15,000', {'rho': 3}, 'resistivity > 12,000 ohm-cm'), ('ASME B31.8S: 1,000', {'rho': [1, 2]}, 'resistivity 1,000–12,000 ohm-cm'), ('ASME B31.8S: <1,000', {'rho': 0}, 'resistivity < 1,000 ohm-cm')]:
    r = R('Default rate when no data', cond)
    add(r['Condition'], 'GTI_2010_Farrag', 'Default (conservative) pitting rate', r['Other value (mm/yr)'], ev, txt, 'pit', 'p80', 'A design default, so compared with the 80th percentile.')
vz = T[('Site datasets', 'E')]['rows'][0]
add('259 pipeline excavations, southern Mexico (mean of sites)', 'CSIC_2011_Velazquez', 'Max pit depth ÷ pipe age', round(vz[1] / vz[11], 4),
    {'rho': rb(vz[5] * 100), 'ph': pb(vz[3]), 'so4': sb(vz[10])}, f'resistivity {vz[5]*100:,.0f} ohm-cm, pH {vz[3]}, sulfate {vz[10]} ppm (site means)', 'pit', 'median',
    'Coated pipelines with CP, and pits only grow after the coating fails, so the true rate is higher than depth ÷ age.')
for x, (rho, ph, so4) in zip(pits, [(1300, 6.5, None), (2700, 8.1, 39.6), (2000, 8.0, 226.82)]):
    ev = {'rho': rb(rho), 'ph': pb(ph)}
    if so4: ev['so4'] = sb(so4)
    add('DNV dig site ' + x['Condition'].split('Site ')[1].split(' (')[0] + ', field max pit ÷ exposure', 'DNV_2009_Krajewski', 'Max pit depth ÷ exposure', x['Pitting rate max (mm/yr)'], ev,
        f'resistivity {rho:,} ohm-cm, pH {ph}' + (f', sulfate {so4:g} ppm' if so4 else ''), 'pit', 'median', 'Coated pipe with CP: expect lower than the bare-steel model.')
mc = T[('MIC (bacteria)', 'C')]['rows']
add('Outdoor burial with active bacteria, Beijing (Q235 and X80Cu, 5–10 months)', 'SpringerNature_2021_Huang', 'Max pit depth ÷ exposure', [min(r[5] for r in mc[3:]), max(r[6] for r in mc[3:])], {'bact': 0}, 'bacteria present', 'pit')
ma = T[('MIC (bacteria)', 'A')]['rows']
en = next(r for r in ma if r[8] == 'ASM_2014_Enning' and r[3] == 'Typical range')
add('SRB on unprotected steel, permanently anoxic ground', 'ASM_2014_Enning', 'Typical corrosion rate (literature summary)', [0.2, 0.4], {'bact': 0, 'soil': 3}, 'bacteria present, high-plasticity clay / organic', 'pit')
kj = next(r for r in ma if r[8] == 'JSCE_1997_Kajiyama' and r[0] == 'Iron bacteria' and r[4] == 'Yes' and 'no CP' in r[3])
add('Sand with iron bacteria, 90 days, no CP', 'JSCE_1997_Kajiyama', 'Maximum weight-loss rate', [0.32, 0.78], {'bact': 0, 'soil': 0}, 'bacteria present, sand', 'pit')
# general (uniform) rates: the pitting model should sit above them
add('Typical soil, ~9 yr (NASEM): general loss', 'NASEM_2023_Committee', 'General rate', R('Typical soil', 'Typical loss')['General rate avg (mm/yr)'], {}, 'none', 'gen')
add('NBS field test, 44 sites: general rate', 'EPRI_2012_Daily', 'General rate', nbs['General rate avg (mm/yr)'], {}, 'none', 'gen')
kc = next(r for r in ma if r[8] == 'JSCE_1997_Kajiyama' and r[3] == 'Free corrosion (no CP)' and r[0] == 'SRB')
add('Clay with SRB, 90 days, no CP', 'JSCE_1997_Kajiyama', 'Uniform weight-loss rate', [0.029, 0.034], {'bact': 0, 'soil': 2}, 'bacteria present, clay', 'gen')
H = T[('Site datasets', 'H')]['rows']; I = T[('Site datasets', 'I')]['rows']
for city, st_ in [('Lagos', 2), ('Port Harcourt', 2), ('Ogbomoso', 2)]:
    hs = [r for r in H if r[0] == city]; is_ = [r[6] for r in I if r[0] == city]
    rho = statistics.mean(r[6] for r in hs); ph = statistics.mean(r[3] for r in hs)
    add(f'{city} soils with active microbes, 10–40 days (Agarry & Salam)', 'SciTechAsia_2016_Agarry', 'Weight-loss rate', [min(is_), max(is_)],
        {'bact': 0, 'soil': st_, 'rho': rb(rho), 'ph': pb(ph)}, f'bacteria present, {hs[0][2].lower()}, resistivity {rho:,.0f} ohm-cm, pH {ph:.1f}', 'gen')
for k_, c_ in [('ER probes, 12 months', 'ER probes'), ('Weight-loss coupons, Trench-A', 'Weight-loss')]:
    r = R('Field ER probes, gas pipeline backfill (GTI test sections)', c_)
    add('GTI gas-pipeline backfill: ' + k_, 'GTI_2010_Farrag', 'General rate', r['General rate avg (mm/yr)'], {}, 'none', 'gen')
add('Malaysia X70 coupons, 5 sites, 12 months', 'UTM_2011_Yahaya', 'Average corrosion rate', [0.08, 0.167], {}, 'none (no soil data in table)', 'gen')
out['published'] = pubs
pit = [p for p in pubs if p['kind'] == 'pit']
out['published_summary'] = {'pit_n': len(pit), 'pit_match': sum(p['verdict'] == 'match' for p in pit),
                            'pit_in80': sum(p['pub'][1] >= p['p10'] and p['pub'][0] <= p['p90'] for p in pit),
                            'gen_n': len(pubs) - len(pit), 'gen_below': sum(p['verdict'].startswith('model higher') for p in pubs if p['kind'] == 'gen')}

(ROOT / 'data' / 'bn-validation.js').write_text('/* Generated by tools/validate_bn.py. Do not edit by hand. */\nwindow.BNV = ' + json.dumps(out, ensure_ascii=False, separators=(',', ':')) + ';\n')

n = out['nbs']
print(f"NBS sites n={n['n']}: Spearman {n['spearman']} (p={n['p']}), log r {n['log_r']}, in 80% PI {n['in80']}/{n['n']}, "
      f"band acc {n['band_acc']} vs prior {n['band_acc_prior']}, RPS {n['rps']} vs prior {n['rps_prior']} (skill {n['skill']}), bias x{n['bias']}, within 2x {n['within2']}, "
      f"max obs {n['obs_max']}, mean P(>=0.4) {n['p_ge04_mean']}, single-input rho {single['rho']} ph {single['ph']}")
for s in sites: print(f"  {s['name'][:28]:28} obs {s['obs']:.3f} med {s['med']:.3f} [{s['p10']:.3f}-{s['p90']:.3f}] {s['soil']}")
print('EPRI rho', res, out['epri_rho']['ratio_pub'], out['epri_rho']['ratio_bn'])
print('EPRI soil', st, out['epri_soil']['spearman'])
print('MIC', out['mic'])
for k in ('dnv', 'gti'): print(k, {x: out[k][x] for x in ('n', 'spearman', 'p', 'obs_median', 'bn_median')})
print('DNV pits', out['dnv_pits'])
for p in pubs: print(f"  [{p['kind']}] {p['label'][:60]:60} pub {p['pub']} pred({p['stat']}) {p['pred']} [{p['p10']}-{p['p90']}] -> {p['verdict']}")
print(out['published_summary'])
