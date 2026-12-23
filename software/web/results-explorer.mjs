import {average, grouped, loadMeasuredDataset, methods, response} from './measured-comparison.mjs?v=cloud-run-v1';

let dataset;
let loading;

const id = name => document.getElementById(name);
const tabs = [...document.querySelectorAll('#study-detail .results-tabs [role="tab"]')];
const classSelect = id('result-class');
const acylScope = id('acyl-scope');
const measure = id('result-measure');
const quantityFormat = new Intl.NumberFormat('en', {maximumFractionDigits: 2});
const quantityUnit = () => 'pmol/mg dry tissue';
let view = 'species';
let activeReference = 0;
let acylClass = '';

function el(tag, text, className) {
  const element = document.createElement(tag);
  if (text !== undefined) element.textContent = text;
  if (className) element.className = className;
  return element;
}

function currentMethod() {
  if (view === 'species') return id('species-level').value;
  if (view === 'classes') return 'classes';
  return acylScope.value === 'carrier' && !acylClass ? 'carrier' : 'pooled';
}

function formatSigned(value, places = 2) {
  if (value === null) return '—';
  const magnitude = Math.abs(value).toFixed(places);
  return (value < 0 ? '−' : value > 0 ? '+' : '') + magnitude;
}

function rowLabel(row) {
  return currentMethod() === 'carrier' ? row.cls + ' · ' + row.label : row.label;
}

function renderRanks(method, grouping, cls) {
  const acyl = view === 'acyls';
  const custom = acyl && (grouping !== 'chain' || Boolean(cls));
  const provisional = custom || method !== 'parent';
  const definition = methods[method];
  const {references, comparisons} = dataset;
  const results = comparisons[[method, grouping, cls].join('|')].map((result, index) =>
    ({index, ...result, contributions: new Map(result.contributions)}));
  const order = [...results].sort((a, b) =>
    Number(Boolean(references[a.index].self)) - Number(Boolean(references[b.index].self)) ||
    (b.score ?? -Infinity) - (a.score ?? -Infinity));
  const labels = {chain: 'acyl chains', carbon: 'chain lengths', doubleBonds: 'Double Bond Number groups'};
  const supportUnits = custom
    ? 'shared ' + (method === 'carrier' && !cls ? 'class × ' + labels[grouping] : labels[grouping])
    : definition.units;
  let rank = 0;
  id('reference-title').textContent = 'Tissue ranking';
  id('rank-method').textContent = [cls ? 'Acyl-chain abundance' : definition.name, custom ? [cls, grouping === 'chain' ? '' : labels[grouping]].filter(Boolean).join(' · ') : '',
    provisional ? 'Exploratory' : ''].filter(Boolean).join(' · ');
  const container = id('reference-rank');
  const scroll = container.scrollTop;
  container.replaceChildren(...order.map(result => {
    const button = el('button', undefined, 'reference-choice');
    button.type = 'button';
    button.dataset.reference = result.index;
    button.setAttribute('aria-pressed', String(result.index === activeReference));
    const reference = references[result.index];
    button.append(
      el('span', result.score === null || reference.self ? '—' : String(++rank), 'rank-position'),
      el('span', reference.name + (reference.self ? ' (query)' : '')),
      el('strong', result.score === null ? 'Unscored' : formatSigned(result.score, 3)),
      el('small', result.support + ' ' + supportUnits, 'rank-support')
    );
    return button;
  }));
  container.scrollTop = scroll;
  const selected = results[activeReference];
  id('comparison-title').textContent = 'Bone marrow vs ' + references[activeReference].name;
  id('comparison-context').textContent = references[activeReference].context;
  id('score-label').textContent = provisional ? 'Exploratory similarity' : 'Cosine similarity';
  id('comparison-score').textContent = selected.score === null ? 'Unscored' : formatSigned(selected.score, 3);
  id('comparison-support').textContent = selected.support + ' ' + supportUnits + ' · minimum ' + selected.minimum;
  const exploratory = id('exploratory-score');
  exploratory.hidden = selected.exploratory === null || custom;
  const exploredUnits = method === 'classes' ? 'measured classes' : definition.units;
  exploratory.textContent = exploratory.hidden ? '' :
    'Exploratory similarity ' + formatSigned(selected.exploratory, 3) + ' · ' + selected.exploredSupport + ' ' + exploredUnits + ' · outside the ranking';
  return selected;
}
function renderClassOptions(panel, method, byClass) {
  const available = byClass ? dataset.measurements.flat().filter(row => row.chains.length)
    : panel.filter(row => method === 'molecular' ? Boolean(row.molecular) : Boolean(row.species));
  const classes = [...new Set(available.map(row => row.cls))].sort();
  const selected = byClass ? acylClass : classSelect.value;
  classSelect.replaceChildren(new Option(byClass ? 'All classes' : 'All classes in chart', ''),
    ...classes.map(cls => new Option(cls, cls)));
  if (classes.includes(selected)) classSelect.value = selected;
}

function featureValues(panel, method, grouping, classChoice) {
  const sourcePanel = classChoice && method !== 'classes' ? panel.filter(lipid => lipid.cls === classChoice) : panel;
  const rows = grouped(sourcePanel, method, grouping);
  const totals = new Map();
  for (const row of rows) {
    const key = method === 'carrier' ? row.cls : '';
    if (!totals.has(key)) totals.set(key, row.samples.map(group => Array(group.length).fill(0)));
    const total = totals.get(key);
    row.samples.forEach((group, i) => group.forEach((value, j) => { total[i][j] += value; }));
  }
  return rows.filter(row => method !== 'classes' || !classChoice || classChoice === row.cls).map(row => {
    const total = totals.get(method === 'carrier' ? row.cls : '');
    return {...row, fraction: row.samples.map((group, i) => 100 * average(group.map((value, j) => value / total[i][j])))};
  });
}
function renderBars(rows, display, method, cls) {
  const chart = id('comparison-bars');
  chart.replaceChildren();
  const isResponse = display === 'response';
  const isFraction = display === 'fraction';
  const groupLabels = ['WT', 'KO'];
  const series = isResponse ? [
    {label: 'Query', color: 'query'},
    {label: 'Reference', color: 'reference'}
  ] : [
    {label: 'Query ' + groupLabels[0], color: 'query control'},
    {label: 'Query ' + groupLabels[1], color: 'query'},
    {label: 'Reference ' + groupLabels[0], color: 'reference control'},
    {label: 'Reference ' + groupLabels[1], color: 'reference'}
  ];
  id('comparison-legend').replaceChildren(...series.map(({label, color}) => el('span', label, color)));
  const format = value => isResponse ? formatSigned(value) : quantityFormat.format(value) + (isFraction ? '%' : '');
  const values = rows.map(row => isResponse ? response(row.amounts) : isFraction ? row.fraction : row.amounts);
  const max = isFraction ? 100 : Math.max(0.001, ...values.flat().map(Math.abs));
  const fractionContext = method === 'carrier' || (method === 'pooled' && cls)
    ? 'within each lipid class' : 'of the common measured pool';
  const comparison = 'Knockout (KO) vs wild type (WT)';
  id('result-scale').textContent = isResponse
    ? comparison + ' · log₂ fold change'
    : (isFraction ? 'Percentage ' + fractionContext : 'Amount (' + quantityUnit() + ')') + ' · ' + comparison;
  const ticks = isResponse ? [-max, 0, max] : [0, max / 2, max];
  const axis = id('comparison-axis');
  axis.hidden = !rows.length;
  axis.firstElementChild.replaceChildren(...ticks.map(value => el('span', format(value))));
  if (!rows.length) chart.append(el('p', 'No eligible measurements for this selection.', 'result-empty'));
  rows.forEach((row, index) => {
    const item = el('div', undefined, 'paired-bar-row');
    const valueBox = el('div', undefined, 'paired-value');
    const track = el('div', undefined, 'paired-track' + (isResponse ? ' signed' : ''));
    for (const [i, value] of values[index].entries()) {
      const {label, color} = series[i];
      const bar = el('i', undefined, color);
      const width = (isResponse ? 50 : 100) * Math.abs(value) / max;
      bar.style.width = width + '%';
      if (isResponse) bar.style.left = (value < 0 ? 50 - width : 50) + '%';
      track.append(bar);
      const formatted = format(value);
      const number = el('span', formatted, color);
      number.setAttribute('aria-label', label + ' ' + formatted);
      valueBox.append(number);
    }
    track.setAttribute('aria-hidden', 'true');
    item.append(el('strong', rowLabel(row)), track, valueBox);
    chart.append(item);
  });
}
function buildTable(table, headings, rows) {
  const header = table.createTHead().insertRow();
  for (const heading of headings) {
    const cell = el('th', heading);
    cell.scope = 'col';
    header.append(cell);
  }
  const body = table.createTBody();
  for (const values of rows) {
    const row = body.insertRow();
    const label = el('th', values[0]);
    label.scope = 'row';
    row.append(label);
    for (const value of values.slice(1)) {
      const cell = row.insertCell();
      if (typeof value === 'object') {
        cell.textContent = value.text;
        cell.dataset.direction = value.direction;
        cell.style.setProperty('--shade', value.shade);
      } else cell.textContent = value;
    }
  }
}

function renderTable(rows, display, comparison) {
  const table = id('comparison-table');
  table.replaceChildren();
  const format = display === 'fraction' ? value => quantityFormat.format(value) + '%' : value => quantityFormat.format(value);
  const column = display === 'fraction' ? 'percentage' : 'amount (' + quantityUnit() + ')';
  id('result-data-summary').textContent = 'Measured values (' + rows.length + ' features)';
  const groupOrder = 'WT → KO';
  buildTable(table, ['Feature', 'Query ' + column + ' · ' + groupOrder, 'Reference ' + column + ' · ' + groupOrder, 'Query log₂ fold change', 'Reference log₂ fold change', 'Score contribution', 'Contributing lipids'], rows.map(row => {
    const values = display === 'fraction' ? row.fraction : row.amounts;
    const [query, ref] = response(row.amounts);
    const contribution = comparison.contributions.get(row.key);
    return [rowLabel(row), format(values[0]) + ' → ' + format(values[1]), format(values[2]) + ' → ' + format(values[3]),
      formatSigned(query), formatSigned(ref), formatSigned(contribution ?? null, 3), [...row.sources].join(', ')];
  }));
}

function renderHeatmap(panel, grouping) {
  const table = id('heatmap-table');
  table.replaceChildren();
  const rows = grouped(panel, 'carrier', grouping);
  const classes = [...new Set(rows.map(row => row.cls))];
  const labels = [...new Set(rows.map(row => row.label))].sort((a, b) => a.localeCompare(b, 'en', {numeric: true}));
  const byKey = new Map(rows.map(row => [row.key, response(row.amounts)[0]]));
  const max = Math.max(0.01, ...[...byKey.values()].map(Math.abs));
  id('heatmap-legend').textContent = 'Query log₂ fold change · teal increase · rose decrease · — unavailable';
  buildTable(table, ['Class', ...labels], classes.map(cls => [cls, ...labels.map(label => {
    const value = byKey.get(cls + '|' + label);
    return value === undefined ? '—' : {
      text: formatSigned(value), direction: value < 0 ? 'down' : 'up',
      shade: Math.round(9 + 43 * Math.abs(value) / max) + '%'
    };
  })]));
}

function renderScoreInputs(rows, comparison) {
  const table = id('score-inputs-table');
  table.replaceChildren();
  id('score-inputs-title').textContent = 'Scoring features (' + rows.length + ')';
  buildTable(table, ['Feature', 'Query log₂ fold change', 'Reference log₂ fold change', 'Cosine contribution'], rows.map(row => {
    const [query, ref] = response(row.amounts);
    const label = row.cls ? row.cls + ' · ' + row.label : row.label;
    return [label, formatSigned(query, 3), formatSigned(ref, 3), formatSigned(comparison.contributions.get(row.key) ?? null, 4)];
  }));
}

function render() {
  const method = currentMethod();
  const panel = dataset.measurements[activeReference];
  const acyl = view === 'acyls';
  const byClass = acyl && acylScope.value === 'carrier';
  const grouping = acyl ? id('acyl-grouping').value : 'chain';
  id('species-level-control').hidden = view !== 'species';
  id('scoring-controls').hidden = view === 'classes';
  id('scoring-help-button').dataset.help = acyl ? 'acyl-scope' : 'resolution';
  id('comparison-help-button').dataset.help = acyl ? 'acyl-grouping' : 'plot';
  id('acyl-scope-control').hidden = id('acyl-grouping-control').hidden = !acyl;
  id('pathway-context').hidden = view !== 'classes';
  id('acyl-heatmap').hidden = !acyl;
  measure.options[2].disabled = view === 'species';
  if (view === 'species' && measure.value === 'fraction') measure.value = 'response';
  const showClass = !acyl || byClass;
  id('result-class-control').hidden = !showClass;
  if (showClass) renderClassOptions(panel, method, byClass);
  const cls = showClass ? classSelect.value : '';
  id('acyl-class-label').textContent = byClass ? 'Lipid class' : 'Class shown';
  const comparison = renderRanks(method, grouping, byClass ? cls : '');
  const display = measure.value;
  const rows = featureValues(panel, method, grouping, cls);
  renderBars(rows, display, method, cls);
  renderTable(rows, display, comparison);
  id('score-inputs').hidden = !acyl || comparison.score === null;
  if (acyl) {
    renderHeatmap(cls ? panel.filter(lipid => lipid.cls === cls) : panel, grouping);
    if (comparison.score !== null) renderScoreInputs(rows, comparison);
  }
}

function activateTab(tab) {
  view = tab.dataset.view;
  for (const button of tabs) {
    button.setAttribute('aria-selected', String(button === tab));
    button.tabIndex = button === tab ? 0 : -1;
  }
  id('result-view').setAttribute('aria-labelledby', tab.id);
  render();
}

for (const [index, tab] of tabs.entries()) {
  tab.addEventListener('click', () => activateTab(tab));
  tab.addEventListener('keydown', event => {
    const positions = {ArrowRight: (index + 1) % tabs.length, ArrowLeft: (index + tabs.length - 1) % tabs.length, Home: 0, End: tabs.length - 1};
    const next = positions[event.key];
    if (next === undefined) return;
    event.preventDefault();
    activateTab(tabs[next]);
    tabs[next].focus();
  });
}
for (const control of ['species-level', 'acyl-grouping', 'result-measure']) {
  id(control).addEventListener('change', render);
}
acylScope.addEventListener('change', () => {
  acylClass = '';
  render();
});
classSelect.addEventListener('change', () => {
  if (view === 'acyls') acylClass = classSelect.value;
  render();
});
id('reference-rank').addEventListener('click', event => {
  const button = event.target.closest('[data-reference]');
  if (button) {
    activeReference = Number(button.dataset.reference);
    render();
    id('reference-rank').querySelector('[aria-pressed="true"]').focus({preventScroll: true});
  }
});
export async function openMeasurementDetail() {
  if (dataset || loading) return;
  const context = id('explorer-context');
  context.textContent = 'Loading tissue profiles…';
  try {
    loading = loadMeasuredDataset();
    dataset = await loading;
    activeReference = dataset.references.findIndex(reference => reference.name === 'Thymus');
    context.textContent = 'Bone marrow query · 18 tissues · 1 study';
    id('explorer-content').hidden = false;
    activateTab(tabs[0]);
  } catch {
    context.textContent = 'Could not load tissue profiles. Try reopening the study detail.';
  } finally {
    loading = null;
  }
}
