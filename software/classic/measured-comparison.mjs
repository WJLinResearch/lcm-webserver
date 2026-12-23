const average = values => values.reduce((sum, value) => sum + value, 0) / values.length;
const geometricMean = values => 2 ** average(values.map(Math.log2));

function measuredPanel(query, reference) {
  const groups = (profile, values) => [values.slice(profile.treatmentCount), values.slice(0, profile.treatmentCount)];
  const parents = Object.entries(query.parents).filter(([key]) => key in reference.parents).map(([key, values]) => ({
    cls: key.split(' ')[0], species: key, molecular: '', chains: [],
    samples: [...groups(query, values), ...groups(reference, reference.parents[key])]
  }));
  const molecular = Object.entries(query.molecular).filter(([key]) => key in reference.molecular).map(([key, info]) => ({
    cls: info.class, species: '', molecular: info.label, chains: info.chains,
    samples: [...groups(query, info.values), ...groups(reference, reference.molecular[key].values)]
  }));
  return [...parents, ...molecular];
}

async function loadMeasuredDataset() {
  const [data, recorded, manifest, detail] = await Promise.all([
    'cers2-explorer-data.json?v=1', 'results.json', 'open_example_manifest.json', 'cers2-detail-rankings.json?v=1'
  ].map(async url => {
    const result = await fetch(url);
    if (!result.ok) throw new Error('CERS2 data unavailable');
    return result.json();
  }));
  if ([data.atlasSha256, recorded.reference_sha256, detail.atlasSha256]
      .some(digest => digest !== manifest.library_sha256)) {
    throw new Error('CERS2 sources differ');
  }
  const query = data.profiles.find(profile => profile.name === recorded.query_tissue);
  const references = data.profiles.map(profile => ({
    name: profile.name,
    self: profile.name === query.name,
    context: profile.name === query.name ? 'Same tissue as the query' : 'Mouse tissue · Cers2 knockout vs wild type',
    recorded: recorded.profiles.find(row => row.tissue === profile.name)
  }));
  const measurements = data.profiles.map(profile => measuredPanel(query, profile));
  return {references, measurements, comparisons: detail.comparisons};
}
const methods = {
  parent: {name: 'Lipid species', minimum: 15, units: 'shared lipid species'},
  molecular: {name: 'Lipid molecular species', minimum: 15, units: 'shared molecular species'},
  classes: {name: 'Lipid class abundance', minimum: 3, units: 'eligible lipid classes'},
  pooled: {name: 'Pooled acyl-chain abundance', minimum: 5, units: 'shared acyl chains'},
  carrier: {name: 'Acyl-chain abundance by lipid class', minimum: 10, units: 'shared class × acyl-chain features'}
};

function grouped(panel, method, grouping = 'chain') {
  const rows = new Map();
  for (const lipid of panel) {
    const add = (key, label, cls) => {
      if (!rows.has(key)) {
        const samples = lipid.samples.map(group => Array(group.length).fill(0));
        rows.set(key, {key, label, cls, samples, sources: new Set(), parents: new Set()});
      }
      const row = rows.get(key);
      lipid.samples.forEach((group, i) => group.forEach((value, j) => { row.samples[i][j] += value; }));
      row.sources.add(lipid.molecular || lipid.species);
      row.parents.add(lipid.species);
    };
    if (method === 'parent' && lipid.species) add(lipid.species, lipid.species, lipid.cls);
    if (method === 'molecular' && lipid.molecular) add(lipid.molecular, lipid.molecular, lipid.cls);
    if (method === 'classes' && lipid.species) add(lipid.cls, lipid.cls, lipid.cls);
    if (method === 'pooled' || method === 'carrier') {
      for (const [carbon, bonds] of lipid.chains) {
        const label = {chain: carbon + ':' + bonds, carbon: 'C' + carbon, doubleBonds: bonds + ' DB'}[grouping];
        const cls = method === 'carrier' ? lipid.cls : '';
        add(cls ? cls + '|' + label : label, label, cls);
      }
    }
  }
  return [...rows.values()].map(row => ({...row, amounts: row.samples.map(geometricMean)}))
    .sort((a, b) => a.key.localeCompare(b.key, 'en', {numeric: true}));
}

const response = amounts => [Math.log2(amounts[1] / amounts[0]), Math.log2(amounts[3] / amounts[2])];

function similarity(rows, method) {
  const classCounts = new Map();
  if (method === 'carrier') {
    for (const row of rows) classCounts.set(row.cls, (classCounts.get(row.cls) ?? 0) + 1);
  }
  let queryNorm = 0, refNorm = 0, dot = 0;
  const contributions = new Map();
  for (const row of rows) {
    const [query, ref] = response(row.amounts);
    const weight = 1 / (classCounts.get(row.cls) ?? 1);
    queryNorm += weight * query * query;
    refNorm += weight * ref * ref;
    dot += weight * query * ref;
    contributions.set(row.key, weight * query * ref);
  }
  const norm = Math.sqrt(queryNorm * refNorm);
  const score = norm > 0 ? dot / norm : null;
  return {score, support: rows.length, contributions: new Map([...contributions].map(([key, value]) => [key, score === null ? null : value / norm]))};
}

function compare(panel, method, grouping = 'chain', cls = '') {
  const custom = grouping !== 'chain' || Boolean(cls);
  const minimum = custom ? 3 : methods[method].minimum;
  const shared = grouped(cls ? panel.filter(lipid => lipid.cls === cls) : panel, method, grouping);
  const eligible = method === 'classes' ? shared.filter(row => row.parents.size >= 2) : shared;
  const result = similarity(eligible, method);
  const scoreable = result.support >= minimum;
  const exploresSmallPanel = method === 'classes' || method === 'pooled' || method === 'carrier';
  const exploratory = !scoreable && exploresSmallPanel && shared.length >= 3 ? similarity(shared, method).score : null;
  return {score: scoreable ? result.score : null, support: result.support,
    contributions: scoreable ? result.contributions : new Map(), exploratory, exploredSupport: shared.length, minimum};
}

export function compareReleasedProfiles(query, reference, fingerprint) {
  const method = {S1: 'parent', S2: 'molecular', C1: 'classes', F1: 'pooled', A1: 'carrier'}[fingerprint];
  const panel = measuredPanel(query, reference);
  const result = compare(panel, method);
  const rows = grouped(panel, method)
    .filter(row => method !== 'classes' || row.parents.size >= 2)
    .map(row => [method === 'carrier' ? row.cls + ' · ' + row.label : row.label, ...response(row.amounts)]);
  return {score: result.score, rows};
}

export {average, compare, grouped, loadMeasuredDataset, measuredPanel, methods, response};
