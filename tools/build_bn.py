"""Build the simple external-corrosion Bayesian network (data/bn-model.js).

Usage: python3 tools/build_bn.py
Reads data/corrosion-db.js (made by build_db.py). No extra packages needed.

Network (bare steel, no coating, no CP):

  Soil corrosivity (resistivity) --\
                                     >-- Electrolyte aggressiveness --\
  pH / acidity --------------------/                                    \
                                                                         >-- Corrosion rate
  Bacteria --------\                                                    /   (max pitting rate)
  Sulfate ----------+-- MIC activity -----------------------------------
  Soil type -------/----------------------------------------------------/

Where each number comes from is written into the model's notes, and shown on the page.
"""
import json, math, random, re, statistics, pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
src = (ROOT / 'data' / 'corrosion-db.js').read_text()
D = json.loads(src[src.index('=') + 1:].rstrip().rstrip(';'))
T = {(k, t['id']): t for k, v in D['tables'].items() for t in v}


def num(v):
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, str):
        m = re.match(r'^\s*[<>]?\s*([\d.,]+)', v)
        if m:
            return float(m.group(1).replace(',', ''))
    return None


def norm(c):
    s = sum(c)
    return [round(x / s, 4) for x in c]


# ---------- states ----------
RHO = ['< 1,000 ohm-cm', '1,000–5,000 ohm-cm', '5,000–12,000 ohm-cm', '> 12,000 ohm-cm']
RHO_RANGE = [(200, 1000), (1000, 5000), (5000, 12000), (12000, 60000)]
PH = ['Acidic (pH < 5.5)', 'Near neutral (5.5–8.5)', 'Alkaline (> 8.5)']
PH_RANGE = [(3.5, 5.5), (5.5, 8.5), (8.5, 10.0)]
SO4 = ['Low (< 150 ppm)', 'Moderate (150–1,500 ppm)', 'High (> 1,500 ppm)']
SOIL = ['Sand / gravel', 'Loam / silt', 'Clay / clay loam', 'High-plasticity clay / organic']
BACT = ['Present', 'Absent']
AGG = ['Low', 'Medium', 'High']
MIC = ['Unlikely', 'Possible', 'Likely']
RATE = ['< 0.05 mm/y', '0.05–0.15 mm/y', '0.15–0.4 mm/y', '≥ 0.4 mm/y']
EDGES = [0.05, 0.15, 0.4]
REP = [0.03, 0.09, 0.25, 0.6]  # representative value of each rate state, for the expected rate

# ---------- priors from the site datasets ----------
A, B, G, H, C, Dsh = (T[('Site datasets', i)] for i in 'ABGHCD')
sites = [(num(r[9]), num(r[7])) for r in A['rows']]
seen = set()
for r in G['rows']:
    if r[0] not in seen:
        seen.add(r[0]); sites.append((num(r[7]), num(r[8])))
sites += [(num(r[3]), num(r[2])) for r in B['rows']]
sites += [(num(r[6]), num(r[3])) for r in H['rows']]
sites += [(num(r[3]) * 100, num(r[2])) for r in C['rows']]  # ohm-m -> ohm-cm
rb = lambda x: 0 if x < 1000 else 1 if x < 5000 else 2 if x < 12000 else 3
pb = lambda x: 0 if x < 5.5 else 1 if x <= 8.5 else 2
rc, pc = [1] * 4, [1] * 3  # add-one smoothing
for rho, ph in sites:
    if rho: rc[rb(rho)] += 1
    if ph: pc[pb(ph)] += 1
so4 = [num(r[12]) for r in B['rows']] + [num(r[5]) for r in C['rows']] + [num(r[4]) * 1000 for r in Dsh['rows']]
so4 = [x for x in so4 if x is not None]
sc = [1] * 3
for x in so4: sc[0 if x < 150 else 1 if x <= 1500 else 2] += 1
soilT = T[('Statistics & models', 'B')]
cnt = {r[0]: r[1] for r in soilT['rows']}
soil_c = [cnt['Sand'] + cnt['Gravel'] + cnt['Wet backfill sand'], cnt['Loam'] + cnt['Sandy loam'], cnt['Clay'] + cnt['Clay loam'], cnt['Organic material']]

# ---------- electrolyte aggressiveness: EN 12501-2 corrosion load from pH + resistivity ----------
def en_load(ph, rho):
    if ph < 3.5: return 'H'
    if ph < 4.5: return 'H' if rho < 4500 else 'MH'
    if ph < 5.5: return 'H' if rho < 4500 else 'MH' if rho < 5000 else 'M'
    if ph < 6.0: return 'H' if rho < 1000 else 'MH' if rho < 5000 else 'M' if rho < 10000 else 'ML'
    return 'H' if rho < 1000 else 'MH' if rho < 3000 else 'M' if rho < 10000 else 'ML' if rho < 20000 else 'L'  # pH 6-9.5 row, also used above 9.5

TO3 = {'L': 0, 'ML': 0, 'M': 1, 'MH': 2, 'H': 2}
random.seed(12501)
agg_cpt = []
for i, (r0, r1) in enumerate(RHO_RANGE):
    for j, (p0, p1) in enumerate(PH_RANGE):
        c = [0, 0, 0]
        for _ in range(20000):
            rho = math.exp(random.uniform(math.log(r0), math.log(r1)))
            ph = random.uniform(p0, p1)
            c[TO3[en_load(ph, rho)]] += 1
        agg_cpt.append({'p': [i, j], 'v': norm(c)})

# ---------- MIC activity: expert judgment from the literature ----------
SO4_SCORE = [0, 1, 2]
SOIL_SCORE = [0, 0.5, 1, 1.5]
def mic_row(b, s, t):
    if b == 1:  # absent (or not detected)
        return [0.85, 0.13, 0.02]
    sc_ = SO4_SCORE[s] + SOIL_SCORE[t]
    if sc_ <= 0.5: return [0.40, 0.45, 0.15]
    if sc_ <= 1.5: return [0.20, 0.45, 0.35]
    if sc_ <= 2.5: return [0.10, 0.30, 0.60]
    return [0.03, 0.17, 0.80]
mic_cpt = [{'p': [b, s, t], 'v': mic_row(b, s, t)} for b in range(2) for s in range(3) for t in range(4)]

# ---------- corrosion rate: lognormal around a median set by the parents ----------
F_AGG = [0.7, 1.0, 1.5]
F_MIC = [1.0, 1.8, 4.0]
F_SOIL = [0.85, 1.0, 1.3, 1.7]
SIGMA = 0.6
Phi = lambda z: 0.5 * (1 + math.erf(z / math.sqrt(2)))
def rate_row(base, a, m, t):
    med = base * F_AGG[a] * F_MIC[m] * F_SOIL[t]
    cdf = [Phi(math.log(e / med) / SIGMA) for e in EDGES]
    return [cdf[0], cdf[1] - cdf[0], cdf[2] - cdf[1], 1 - cdf[2]]

prior = {'rho': norm(rc), 'ph': norm(pc), 'so4': norm(sc), 'soil': norm(soil_c), 'bact': [0.5, 0.5]}

def marginal(base):
    """Marginal P(rate states) and median of the full mixture, by enumeration."""
    pa = [0, 0, 0]
    for row in agg_cpt:
        w = prior['rho'][row['p'][0]] * prior['ph'][row['p'][1]]
        for k in range(3): pa[k] += w * row['v'][k]
    out = [0] * 4; mix = []
    for row in mic_cpt:
        b, s, t = row['p']
        w = prior['bact'][b] * prior['so4'][s] * prior['soil'][t]
        for m in range(3):
            for a in range(3):
                ww = w * row['v'][m] * pa[a]
                rr = rate_row(base, a, m, t)
                for k in range(4): out[k] += ww * rr[k]
                mix.append((base * F_AGG[a] * F_MIC[m] * F_SOIL[t], ww))
    # median of the lognormal mixture by bisection
    lo, hi = 1e-4, 10
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        c = sum(w * Phi(math.log(mid / med) / SIGMA) for med, w in mix)
        lo, hi = (mid, hi) if c < 0.5 else (lo, mid)
    return out, mid

# calibrate the base median so the whole network's median pitting rate matches the NBS sites
nbs_pit = [num(r[10]) for r in A['rows'] if num(r[10])]
target = statistics.median(nbs_pit)
lo, hi = 0.01, 1.0
for _ in range(60):
    mid = math.sqrt(lo * hi)
    _, med = marginal(mid)
    lo, hi = (mid, hi) if med < target else (lo, mid)
BASE = round(mid, 4)
marg, med = marginal(BASE)
rate_cpt = [{'p': [a, m, t], 'v': [round(x, 4) for x in rate_row(BASE, a, m, t)]} for a in range(3) for m in range(3) for t in range(4)]

model = {
  'title': 'Simple external corrosion Bayesian network (bare steel, no CP)',
  'built_from': D['file'],
  'nodes': [
    {'id': 'rho', 'n': 'Soil corrosivity (resistivity)', 'kind': 'input', 'states': RHO, 'parents': [], 'cpt': [{'p': [], 'v': prior['rho']}],
     'note': f'Prior = share of {sum(rc) - 4} soils in the site datasets (NBS 1934, GTI 2010, DNV 2009, Agarry 2016, Dong 2024) in each band, with add-one smoothing. Bands follow EPRI Table 5-3 and ASME B31.8S (1,000 ohm-cm).'},
    {'id': 'ph', 'n': 'pH / acidity', 'kind': 'input', 'states': PH, 'parents': [], 'cpt': [{'p': [], 'v': prior['ph']}],
     'note': f'Prior = share of {sum(pc) - 3} soils with a pH in the same site datasets, add-one smoothing. pH < 5.5 is "severe" in the soil pH classification; 4.5–8.5 has little effect on its own.'},
    {'id': 'so4', 'n': 'Sulfate', 'kind': 'input', 'states': SO4, 'parents': [], 'cpt': [{'p': [], 'v': prior['so4']}],
     'note': f'Prior = share of {len(so4)} sulfate measurements (DNV 2009, Dong 2024, Su 2019), add-one smoothing. Bands follow the sulfate classification (150 and 1,500 ppm).'},
    {'id': 'soil', 'n': 'Soil type', 'kind': 'input', 'states': SOIL, 'parents': [], 'cpt': [{'p': [], 'v': prior['soil']}],
     'note': f'Prior = DNV dig-site soil samples by type (EPRI 2012, Table B-1; {sum(soil_c)} samples, fill and "other" left out).'},
    {'id': 'bact', 'n': 'Bacteria (SRB / MIC-related)', 'kind': 'input', 'states': BACT, 'parents': [], 'cpt': [{'p': [], 'v': prior['bact']}],
     'note': 'No prevalence data in the database, so 50/50 (uninformative). Set it from a culture or qPCR test.'},
    {'id': 'agg', 'n': 'Electrolyte aggressiveness', 'kind': 'mid', 'states': AGG, 'parents': ['rho', 'ph'], 'cpt': agg_cpt,
     'note': 'EN 12501-2 corrosion load from pH and resistivity (Corrosivity criteria table). Each row is the share of (pH, resistivity) points spread evenly across the two bands that fall in each load: Low = low or medium-low load, Medium = medium, High = medium-high or high. Alkaline soils use the pH 6–9.5 row.'},
    {'id': 'mic', 'n': 'MIC activity', 'kind': 'mid', 'states': MIC, 'parents': ['bact', 'so4', 'soil'], 'cpt': mic_cpt,
     'note': 'Expert judgment from the Key findings: SRB need bacteria, sulfate to reduce, and low-oxygen fine or poorly drained soil (NASEM 2023); sulfate > 500 ppm needs special measures against MIC (NACE TEG 187X). Score = sulfate (0/1/2) + soil (sand 0, loam 0.5, clay 1, organic 1.5); a higher score shifts weight to "Likely". With no bacteria detected MIC is mostly unlikely.'},
    {'id': 'rate', 'n': 'Corrosion rate (max pitting, bare steel)', 'kind': 'output', 'states': RATE, 'parents': ['agg', 'mic', 'soil'], 'cpt': rate_cpt,
     'note': (f'Lognormal pitting rate with median = {BASE} mm/y × aggressiveness factor ({"/".join(map(str, F_AGG))} for low/medium/high) × MIC factor ({"/".join(map(str, F_MIC))}) × soil factor ({"/".join(map(str, F_SOIL))}), spread σ = {SIGMA} (natural log). '
              f'Base median calibrated so the whole network gives the NBS median pitting rate ({target:.3f} mm/y). Aggressiveness factor: NBS pitting by EN 12501 load (×1.1 high vs medium) and EPRI Table 5-3 by resistivity (×1.8 lowest vs highest band). '
              'MIC factor: lab rates with vs without bacteria (median ×7, MIC tab table B), reduced because lab tests under disbonded coating are a worst case. Soil factor: about half the spread of the EPRI Table 5-2 upper-bound rates by soil type, because resistivity already carries part of the soil effect; sand set below loam per NASEM 2023. 0.4 mm/y is the NACE SP0502 default pitting rate.')},
  ],
  'rep': REP,
  'rate_model': {'base': BASE, 'f_agg': F_AGG, 'f_mic': F_MIC, 'f_soil': F_SOIL, 'sigma': SIGMA},
  'checks': {'median': round(med, 4), 'target_median': round(target, 4), 'p_ge_04': round(marg[3], 4), 'marginal': [round(x, 4) for x in marg]},
}
(ROOT / 'data' / 'bn-model.js').write_text('/* Generated by tools/build_bn.py. Do not edit by hand. */\nwindow.BN = ' + json.dumps(model, ensure_ascii=False, separators=(',', ':')) + ';\n')
print('base median', BASE, '| network median', round(med, 4), 'target', round(target, 4), '| marginal', [round(x, 3) for x in marg])
print('priors', prior)
for row in agg_cpt: print('agg', row)
