import {readFile, writeFile} from 'node:fs/promises';
import {compare, compareReleasedProfiles, measuredPanel} from './measured-comparison.mjs';

const data = await readFile(new URL('./cers2-explorer-data.json', import.meta.url), 'utf8').then(JSON.parse);
const frozen = await readFile(new URL('./results.json', import.meta.url), 'utf8').then(JSON.parse);
const rankings = {};
for (const query of data.profiles) {
  const views = {};
  for (const fingerprint of ['S1', 'S2', 'C1', 'F1', 'A1']) {
    views[fingerprint] = data.profiles.filter(ref => ref !== query).map(ref => {
      const {score, rows} = compareReleasedProfiles(query, ref, fingerprint);
      if (query.name === frozen.query_tissue && fingerprint === 'S1') {
        const expected = frozen.profiles.find(record => record.tissue === ref.name);
        if (score === null || Math.abs(score - expected.score) > 1e-12 || rows.length !== expected.shared_features) {
          throw new Error('Released Species scores differ from the frozen example');
        }
      }
      const features = rows.sort((a,b) => Math.max(Math.abs(b[1]),Math.abs(b[2])) -
        Math.max(Math.abs(a[1]),Math.abs(a[2]))).slice(0,6);
      return {profile: ref.name, score, shared_features: rows.length, features};
    }).sort((a, b) => (b.score ?? -Infinity) - (a.score ?? -Infinity));
  }
  rankings[query.name] = views;
}
const output = {atlasSha256: data.atlasSha256, rankings};
await writeFile(new URL('./cers2-rankings.json', import.meta.url), JSON.stringify(output) + '\n');

const query = data.profiles.find(item => item.name === frozen.query_tissue);
const panels = data.profiles.map(ref => measuredPanel(query, ref));
const classes = [...new Set(panels.flat().filter(row => row.chains.length).map(row => row.cls))];
const settings = ['parent', 'molecular', 'classes'].map(method => [method, 'chain', '']);
for (const grouping of ['chain', 'carbon', 'doubleBonds']) {
  settings.push(['carrier', grouping, '']);
  for (const cls of ['', ...classes]) settings.push(['pooled', grouping, cls]);
}
const comparisons = Object.fromEntries(settings.map(([method, grouping, cls]) => [
  [method, grouping, cls].join('|'),
  panels.map(panel => {
    const result = compare(panel, method, grouping, cls);
    return {...result, contributions: [...result.contributions]};
  })
]));
await writeFile(new URL('./cers2-detail-rankings.json', import.meta.url),
  JSON.stringify({atlasSha256: data.atlasSha256, comparisons}) + '\n');
