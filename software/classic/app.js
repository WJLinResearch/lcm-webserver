import {MAX_FILE_BYTES, readCsv, checkCsv, lipidColumn, writeCsv} from './csv.mjs?v=cloud-run-v1';
import {setupAnalysis} from './analysis.mjs?v=cloud-run-v1';
import {openMeasurementDetail} from './results-explorer.mjs?v=cloud-run-v1';
import {studyDetails} from './dataset-metadata.mjs?v=cloud-run-v1';

const byId = id => document.getElementById(id);
const mode = byId('input-mode');
const fileInput = byId('query-file');
const dropZone = byId('drop-zone');
const status = byId('upload-status');
const issues = byId('upload-issues');
const preview = byId('preview');
const settingsButton = byId('download-settings');
const groupRoles = new Map();
const formats = {
  log2FC: {hint:'Required columns: lipid and log2FC.', example:'example_query.csv'},
  quantities: {hint:'Required columns: lipid, control and treatment.', example:'quantity_template.csv'},
  samples: {hint:'Use lipid and one column per sample.', example:'samples_template.csv'}
};
let input = null;
let loadId = 0;

function node(tag, text, className) {
  const element = document.createElement(tag);
  if (text !== undefined) element.textContent = text;
  if (className) element.className = className;
  return element;
}

function download(name, data, type) {
  const url = URL.createObjectURL(new Blob([data], {type}));
  const link = node('a');
  link.href = url;
  link.download = name;
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 30000);
}

function setStatus(message, tone = '') {
  status.textContent = message;
  status.dataset.tone = tone;
  status.hidden = !message;
}

function renderRoles() {
  groupRoles.clear();
  const rolePanel = byId('column-roles');
  rolePanel.replaceChildren();
  if (!input || mode.value !== 'samples') return;
  const lipid = lipidColumn(input.table.columns);
  for (const [i, column] of input.table.columns.entries()) {
    if (i === lipid || !column) continue;
    const label = node('label', column);
    const select = node('select');
    select.setAttribute('aria-label', column);
    for (const [value, title] of [['ignore','Ignore'],['control','Control'],['treatment','Treatment']]) {
      const option = node('option', title);
      option.value = value;
      select.append(option);
    }
    select.addEventListener('change', () => {
      groupRoles.set(column, select.value);
      validate();
    });
    label.append(select);
    rolePanel.append(label);
  }
}

function renderPreview(table) {
  const header = node('thead');
  const headings = node('tr');
  const visible = table.columns.slice(0, 7);
  for (const name of ['Line', ...visible]) {
    const th = node('th', name || '(unnamed)');
    th.scope = 'col';
    headings.append(th);
  }
  header.append(headings);
  const body = node('tbody');
  for (const row of table.rows.slice(0, 5)) {
    const tr = node('tr');
    for (const value of [row.line, ...visible.map((_, i) => row.fields[i] ?? '')]) tr.append(node('td', String(value)));
    body.append(tr);
  }
  preview.replaceChildren(header, body);
  byId('preview-count').textContent = `· first ${Math.min(table.rows.length, 5)} rows, ${visible.length} of ${table.columns.length} columns`;
  byId('preview-box').hidden = false;
}

function validate() {
  if (!input) return;
  const result = checkCsv(input.table, mode.value, groupRoles);
  input.result = result;
  const good = !result.errors.length;
  settingsButton.disabled = !good;
  analysis.inputChanged();
  setStatus(`${input.name} · ${input.table.rows.length} rows · ${good ? `${result.checked} valid lipid records` : 'Check the validation messages'}`, good ? 'good' : 'bad');
  issues.replaceChildren(
    ...result.errors.map(message => node('li', message, 'error')),
    ...result.warnings.map(message => node('li', message))
  );
}

function setMode() {
  const format = formats[mode.value];
  byId('format-hint').textContent = format.hint;
  byId('template-link').href = format.example;
  byId('sample-groups').hidden = !input || mode.value !== 'samples';
  byId('quantity-settings').hidden = mode.value === 'log2FC';
  renderRoles();
  validate();
}

function acceptText(text, name) {
  const table = readCsv(text);
  input = {table, text, name, result:null};
  byId('clear-file').hidden = false;
  byId('upload-results').hidden = false;
  renderPreview(table);
  setMode();
}

function resetUpload() {
  input = null;
  fileInput.value = '';
  preview.replaceChildren();
  issues.replaceChildren();
  settingsButton.disabled = true;
  byId('upload-results').hidden = true;
  byId('preview-box').hidden = true;
  byId('clear-file').hidden = true;
  setStatus('');
  analysis.inputChanged();
  setMode();
}

async function readFile(file) {
  const request = ++loadId;
  resetUpload();
  if (!file) return;
  try {
    if (!/\.csv$/i.test(file.name)) throw new Error('Choose a CSV file.');
    if (file.size > MAX_FILE_BYTES) throw new Error('The CSV is larger than 12 MiB.');
    setStatus('Reading CSV…');
    const text = new TextDecoder('utf-8', {fatal:true}).decode(await file.arrayBuffer());
    if (request === loadId) acceptText(text, file.name);
  } catch (error) {
    if (request === loadId) setStatus(error instanceof TypeError ? 'Save your file as a UTF-8 CSV.' : error.message, 'bad');
  }
}

mode.addEventListener('change', setMode);
byId('pick-file').addEventListener('click', () => fileInput.click());
fileInput.addEventListener('change', () => readFile(fileInput.files[0]));
byId('clear-file').addEventListener('click', () => { loadId++; resetUpload(); byId('pick-file').focus(); });
dropZone.addEventListener('dragover', event => {
  event.preventDefault();
  dropZone.classList.add('dragging');
});
dropZone.addEventListener('dragleave', () => dropZone.classList.remove('dragging'));
dropZone.addEventListener('drop', event => {
  event.preventDefault();
  dropZone.classList.remove('dragging');
  const files = event.dataTransfer.files;
  if (files.length === 1) readFile(files[0]);
  else if (files.length > 1) { ++loadId; resetUpload(); setStatus('Select one CSV file at a time.', 'bad'); }
});
function uploadRequest() {
  if (!input?.result || input.result.errors.length) return null;
  const summary = mode.value === 'log2FC';
  const options = {
    mode: mode.value,
    name_parser: 'goslin',
    fingerprint: 'S1',
    query_source: 'uploaded'
  };
  if (!summary) {
    options.quantification = byId('quant-type').value;
    options.denominator = byId('denominator').value;
  }
  if (mode.value === 'samples') {
    options.controls = input.result.controls;
    options.treatments = input.result.treatments;
  }
  return {options, table: input.table, text: input.text, name: input.name};
}

const analysis = setupAnalysis({
  getUpload: uploadRequest,
  downloadRows: (name, rows) => download(name, writeCsv(rows), 'text/csv;charset=utf-8')
});
settingsButton.addEventListener('click', () => {
  const request = uploadRequest();
  if (request) download('lcm-options.json', JSON.stringify(request.options, null, 2) + '\n', 'application/json');
});
for (const name of ['quant-type', 'denominator']) byId(name).addEventListener('change', analysis.clear);


let dataset;
let visible = [];
let metric = 'score';
let activeTissue;
const chart = byId('tissue-chart');
const table = byId('tissue-table');
const evidenceStatus = byId('explore-status');
const filter = byId('tissue-filter');
const sort = byId('tissue-sort');
const formatScore = value => value === null ? '—' : (value > 0 ? '+' : '') + value.toFixed(3);
const formatShared = value => value === null ? '—' : String(value);
const isQuery = tissue => tissue.tissue === dataset.query_tissue;

function selectTissue(tissue) {
  activeTissue = tissue?.tissue;
  byId('tissue-detail').replaceChildren(
    node('strong', tissue ? tissue.tissue + (isQuery(tissue) ? ' · query tissue' : '') : 'No tissue selected'),
    node('p', tissue ? `Cosine similarity ${formatScore(tissue.score)} · ${formatShared(tissue.shared_features)} shared lipid species` : 'Change the filter to see results.')
  );
  for (const button of chart.children) button.setAttribute('aria-pressed', button.dataset.tissue === activeTissue);
  for (const row of table.children) row.classList.toggle('selected', row.dataset.tissue === activeTissue);
}

function chartRow(tissue, maxShared) {
  const button = node('button', undefined, 'chart-row');
  button.type = 'button';
  button.dataset.tissue = tissue.tissue;
  const track = node('span', undefined, metric === 'score' ? 'chart-track signed' : 'chart-track');
  const value = tissue[metric];
  const signed = metric === 'score';
  const label = signed ? formatScore(value) : formatShared(value);
  track.setAttribute('aria-hidden','true');
  if (value !== null) {
    const bar = node('span', undefined, `chart-bar${signed && value < 0 ? ' inverse' : ''}`);
    const size = signed ? Math.abs(value) * 50 : value * 100 / maxShared;
    bar.style.left = `${signed ? 50 - (value < 0 ? size : 0) : 0}%`;
    bar.style.width = `${size}%`;
    track.append(bar);
  }
  button.append(
    node('span', tissue.tissue, 'chart-tissue'), track,
    node('span', label, 'chart-value')
  );
  button.setAttribute('aria-label', `${tissue.tissue}, ${signed ? 'Cosine similarity' : 'shared lipid species'} ${label}`);
  button.title = tissue.tissue;
  button.addEventListener('click', () => selectTissue(tissue));
  return button;
}

function tableRow(tissue) {
  const row = node('tr');
  row.dataset.tissue = tissue.tissue;
  const cell = node('td');
  const button = node('button', tissue.tissue, 'text-button');
  button.type = 'button';
  button.addEventListener('click', () => selectTissue(tissue));
  cell.append(button);
  if (isQuery(tissue)) cell.append(node('span', 'Query', 'inline-tag'));
  row.append(cell, node('td', formatScore(tissue.score)), node('td', formatShared(tissue.shared_features)));
  return row;
}

function drawEvidence() {
  if (!dataset) return;
  const term = filter.value.trim().toLowerCase();
  const key = sort.value;
  const maxShared = Math.max(1, ...dataset.profiles.map(row => row.shared_features ?? 0));
  visible = dataset.profiles.filter(row => row.tissue.toLowerCase().includes(term)).sort((a, b) =>
    key === 'tissue' ? a.tissue.localeCompare(b.tissue) :
      (b[key] ?? -2) - (a[key] ?? -2) || a.tissue.localeCompare(b.tissue));
  const ticks = metric === 'score' ? ['−1','0','+1'] : ['0', String(maxShared)];
  byId('axis-labels').replaceChildren(...ticks.map(tick => node('span', tick)));
  chart.replaceChildren(...visible.map(row => chartRow(row, maxShared)));
  table.replaceChildren(...visible.map(tableRow));
  selectTissue(visible.find(row => row.tissue === activeTissue) ?? visible[0]);
  evidenceStatus.textContent = visible.length ?
    `${visible.length} of ${dataset.profiles.length} tissues · ${visible.filter(row => row.score !== null).length} scored` :
    'No tissues match this filter.';
  byId('download-tissues').disabled = !visible.length;
}

byId('chart-toggle').addEventListener('click', event => {
  const button = event.target.closest('button[data-metric]');
  if (!button) return;
  metric = button.dataset.metric;
  for (const candidate of byId('chart-toggle').children) candidate.setAttribute('aria-pressed', candidate === button);
  drawEvidence();
});
filter.addEventListener('input', drawEvidence);
sort.addEventListener('change', drawEvidence);
byId('download-tissues').addEventListener('click', () => {
  const fields = ['tissue','score','shared_features','status'];
  download('LCM-CERS2-tissue-evidence.csv', writeCsv([fields, ...visible.map(row => fields.map(field => row[field]))]), 'text/csv;charset=utf-8');
});

async function loadEvidence() {
  try {
    const response = await fetch('results.json');
    if (!response.ok) throw new Error();
    dataset = await response.json();
    activeTissue = dataset.query_tissue;
    byId('ref-count').textContent = dataset.profiles.length;
    byId('target-score').textContent = formatScore(dataset.score);
    drawEvidence();
  } catch {
    evidenceStatus.textContent = 'Could not load tissue scores. See Documentation for downloads.';
  }
}

byId('faq-search').addEventListener('input', event => {
  const term = event.target.value.trim().toLowerCase();
  const questions = [...document.querySelectorAll('.faq-list details')];
  for (const question of questions) question.hidden = !question.textContent.toLowerCase().includes(term);
  byId('faq-empty').hidden = questions.some(question => !question.hidden);
});

const pages = [...document.querySelectorAll('main > [data-page]')];
const siteTabs = [...document.querySelectorAll('.site-tabs a')];
const analysisViews = [...document.querySelectorAll('[data-analysis-view]')];
const analysisTabs = [...document.querySelectorAll('.analysis-inputs a')];
const helpDialog = byId('context-help');

function showPage(hash, moveFocus = false) {
  const target = byId({'#full-methods': 'fingerprints', '#atlas-query': 'explore'}[hash] ?? hash.slice(1));
  const page = target?.closest('[data-page]') ?? byId('home');
  for (const panel of pages) panel.hidden = panel !== page;
  const navId = ['cers2', 'analysis'].includes(page.id) ? 'analysis' : page.id;
  const workspace = page.id === 'analysis'
    ? target?.closest('[data-analysis-view]')?.id ?? analysisViews.find(panel => !panel.hidden)?.id ?? 'upload'
    : '';
  if (workspace) {
    for (const panel of analysisViews) panel.hidden = panel.id !== workspace;
    for (const link of analysisTabs) {
      if (link.hash === '#' + (workspace === 'study-detail' ? 'explore' : workspace)) link.setAttribute('aria-current', 'page');
      else link.removeAttribute('aria-current');
    }
  }
  analysis.showInput(workspace);
  if (workspace === 'study-detail') openMeasurementDetail();
  document.title = page.id === 'home' ? 'LCM · Lipidomic Connectivity Map' :
    page.querySelector('h2').textContent + ' · LCM';
  for (const link of siteTabs) {
    if (link.hash === '#' + navId) link.setAttribute('aria-current', 'page');
    else link.removeAttribute('aria-current');
  }
  if (target?.tagName === 'DETAILS') target.open = true;
  if (hash && hash !== '#main') {
    const destination = target?.closest('[data-page]') === page ? target : page;
    if (moveFocus) {
      const heading = destination.querySelector('summary, h1, h2, h3') ?? destination;
      if (!heading.matches('summary')) heading.tabIndex = -1;
      heading.focus({preventScroll: true});
    }
    requestAnimationFrame(() => {
      if (page.hidden || helpDialog.open) return;
      if (destination === page || destination.hasAttribute('data-analysis-view')) window.scrollTo(0, 0);
      else destination.scrollIntoView();
    });
  }
}

document.addEventListener('click', event => {
  const help = event.target.closest('button[data-help]');
  if (help) {
    const template = byId('help-' + help.dataset.help);
    byId('context-help-title').textContent = template.dataset.title;
    byId('context-help-body').replaceChildren(template.content.cloneNode(true));
    helpDialog.showModal();
    return;
  }
  if (event.button !== 0 || event.metaKey || event.ctrlKey || event.altKey || event.shiftKey) return;
  const link = event.target.closest('a[href^="#"]');
  if (link?.hash === '#main') {
    event.preventDefault();
    byId('main').focus();
    return;
  }
  if (!link || !byId(link.hash.slice(1))?.closest('[data-page]')) return;
  event.preventDefault();
  if (helpDialog.open) helpDialog.close();
  if (link.hash !== location.hash) history.pushState(null, '', link.hash);
  showPage(link.hash, true);
  if (link.dataset.study) sourcesReady.then(() => analysis.chooseStudy(link.dataset.study, link.hasAttribute('data-run-example')));
});

window.addEventListener('hashchange', () => showPage(location.hash));
window.addEventListener('popstate', () => showPage(location.hash));
showPage(location.hash);
loadEvidence();


const datasetIndex = byId('dataset-list');
const datasetSearch = byId('dataset-search');
let sourceFamilies = [];

let catalogueAvailability = null;

function sourceRow(study) {
  const row = node('li', undefined, 'dataset-row');
  const detail = node('div');
  detail.append(node('strong', study.name));
  const coverage = study.experimentalProfiles
    ? study.experimentalProfiles + ' experimental ' + (study.experimentalProfiles === 1 ? 'profile' : 'profiles')
    : 'Disease-only source';
  const settings = catalogueAvailability?.sources[study.sourceId];
  const available = settings && Object.values(settings).some(count => count > 0);
  const access = !study.experimentalProfiles ? 'Outside the experimental atlas'
    : !settings ? 'Comparison availability could not be checked'
    : available ? (settings['S1|abundance'] > 0 ? 'Scorable comparisons available' : 'Scorable comparisons available in other modes')
    : 'No scorable comparisons in the current release';
  detail.append(node('p', [coverage, ...study.accessions, access].join(' · ')));
  detail.append(studyDetails(study));
  const actions = node('div', undefined, 'dataset-actions');
  study.sourceLinks.forEach((url, i) => {
    const link = node('a', study.sourceLinks.length === 1 ? 'Original source ↗' : 'Original source ' + (i + 1) + ' ↗');
    link.href = url;
    actions.append(link);
  });
  if (available) {
    const explore = node('a', 'Explore study');
    explore.href = '#explore';
    explore.dataset.study = study.sourceId;
    actions.prepend(explore);
  }
  row.append(detail, actions);
  return row;
}

function renderSourceIndex() {
  const term = datasetSearch.value.trim().toLowerCase();
  const visible = sourceFamilies.filter(study =>
    [study.name, study.legacy_name, study.article_title, ...study.accessions, ...study.sourceLinks].join(' ').toLowerCase().includes(term)
  );
  datasetIndex.replaceChildren(...visible.map(sourceRow));
  byId('dataset-count').textContent = visible.length
    ? visible.length + ' of ' + sourceFamilies.length + ' source families'
    : 'No matching sources.';
}

function renderCoverageBars(container, groups) {
  const max = Math.max(1, ...groups.map(group => group.count));
  container.replaceChildren(...groups.map(({label, count}) => {
    const row = node('li');
    const track = node('span', undefined, 'coverage-track');
    track.setAttribute('aria-hidden', 'true');
    const bar = node('span', undefined, 'coverage-bar');
    bar.style.width = (100 * count / max) + '%';
    track.append(bar);
    row.append(node('span', label), track, node('strong', count));
    return row;
  }));
}

function renderOverview(atlas) {
  byId('overview-profiles').textContent = atlas.experimentalProfiles;
  byId('overview-targets').textContent = atlas.geneticTargets;
  byId('overview-breakdown').textContent = atlas.experimentalSources + ' experimental sources · ' +
    atlas.organisms.length + ' recorded atlas species · ' + atlas.geneticProfiles + ' genetic and ' +
    atlas.compoundProfiles + ' compound profiles';
  byId('overview-species').replaceChildren(...atlas.organisms.map(item => {
    const row = node('tr');
    const label = node('th', item.name);
    label.scope = 'row';
    const taxon = node('i', item.scientificName);
    label.append(taxon);
    row.append(label, node('td', item.profiles), node('td', item.geneticTargets));
    return row;
  }));
}

async function loadSourceIndex() {
  try {
    const response = await fetch('datasets.json?v=cloud-run-v1');
    if (!response.ok) throw new Error();
    const datasetData = await response.json();
    sourceFamilies = datasetData.sources;
    analysis.setSources(sourceFamilies);
    catalogueAvailability = await analysis.getSourceAvailability();
    renderOverview(datasetData.overview);
    renderCoverageBars(byId('coverage-organisms'), datasetData.overview.organisms.map(item => ({
      label: item.name, count: item.profiles
    })));
    const sizes = [['1 profile', 1, 1], ['2–4 profiles', 2, 4], ['5–9 profiles', 5, 9], ['10+ profiles', 10, Infinity]];
    renderCoverageBars(byId('coverage-study-sizes'), sizes.map(([label, low, high]) => ({
      label, count: sourceFamilies.filter(study => study.experimentalProfiles >= low && study.experimentalProfiles <= high).length
    })));
    const count = sourceFamilies.reduce((total, study) => total + study.experimentalProfiles, 0);
    const openCount = sourceFamilies.filter(study => study.interactive)
      .reduce((total, study) => total + study.experimentalProfiles, 0);
    byId('dataset-summary').textContent = count + ' experimental profiles · ' + sourceFamilies.length +
      ' source families · ' + count + ' profiles with precomputed comparisons';
    renderSourceIndex();
    datasetSearch.addEventListener('input', renderSourceIndex);
  } catch {
    analysis.setSources([]);
    byId('dataset-summary').textContent = 'Could not load the source index.';
    byId('overview-breakdown').textContent = 'Atlas coverage could not load.';
  }
}

byId('home-search-form').addEventListener('submit', event => {
  event.preventDefault();
  history.pushState(null, '', '#explore');
  analysis.searchStudies(byId('home-search').value);
  showPage('#explore', true);
});
const sourcesReady = loadSourceIndex();
window.LCMClassic = {
  async selectProfile(profileId) {
    await sourcesReady;
    showPage('#explore');
    await analysis.chooseProfile(profileId);
  }
};
