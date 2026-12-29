import {lipidGroupLabel} from '/lipid-labels.mjs';
import {renderResults,referenceQCCounts} from '/results-view.mjs';
import {qcLabel,qcText,qcTree} from './qc-display.mjs';
import {liveChainView,compareLiveChain,readChainAnnotation} from './chain-comparison.mjs?v=cloud-run-v1';
import {csvResponses} from './upload-input.mjs?v=cloud-run-v1';
import {comparisonTitle, comparisonLabel, comparisonTarget, profileDetails} from './dataset-metadata.mjs?v=cloud-run-v1';
import {compareAtlasUpload} from './atlas-upload.mjs?v=cloud-run-v1';
import {loadAnalysisConfiguration,analyzeOnServer} from './backend-client.mjs?v=cloud-run-v1';

const id = name => document.getElementById(name);
const number = (value, decimals = 3) => value == null || !Number.isFinite(Number(value))
  ? '—' : Number(value).toFixed(decimals);
const measurementNumber = (value, decimals=3, compact=false) => {
  if (!Number.isFinite(value)) return 'NA';
  const magnitude=Math.abs(value);
  return magnitude>0&&(magnitude<10**(-decimals)||(compact&&magnitude>=1e4))
    ? value.toExponential(decimals) : number(value,decimals);
};
const scoreModeNames = {abundance:'Abundance change',study:'Full-panel Percentage (%)',matched:'Shared-panel Percentage (%)'};
const scoringReason = status => ({reference_panel_statistics_unavailable:'Insufficient reference support for this lipid panel.',shared_panel_statistics_unavailable:'Insufficient reference support for this shared panel.',baseline_quantities_unavailable:'Required reference measurements are unavailable.',reference_QC:'The reference does not meet this fingerprint’s eligibility rules.',insufficient_features:'Too few supported shared features.',zero_response_norm:'The response vector has zero magnitude.'}[status]??status.replaceAll('_',' '));

async function readResultJSON(url) {
  const response = await fetch(url+(url.includes('?')?'&':'?')+'v=cloud-run-v1');
  if(response.ok&&(response.headers.get('content-type')||'').includes('application/json'))return response.json();
  if (!response.ok) throw new Error('Result data could not load. Please refresh and try again.');
  if (url.endsWith('.gz') && !/\bgzip\b/i.test(response.headers.get('content-encoding')??'')) {
    if (!('DecompressionStream' in window)) throw new Error('This browser needs an update to read the composition results.');
    return new Response(response.body.pipeThrough(new DecompressionStream('gzip'))).json();
  }
  return response.json();
}
const assetPath = (query,suffix='') => query.results.replace(/\.json(?:\.gz)?$/,suffix+'.json.gz');
const publicStudy = 'cers2_18tissues_2025';
const studyMatches = (study, term) => [study.name, study.legacy_name, study.article_title, ...study.accessions, ...study.sourceLinks].join(' ').toLowerCase().includes(term);
const onMac = false;

const windowsBytes = new Map(Array.from({length:256}, (_,byte) =>
  [new TextDecoder('windows-1252').decode(new Uint8Array([byte])),byte]));
function readableText(value) {
  let text = String(value ?? '');
  if (/[ÃÂÎÏâð]/.test(text) && [...text].every(char => windowsBytes.has(char))) {
    try {
      const decoded = new TextDecoder('utf-8',{fatal:true}).decode(new Uint8Array([...text].map(char => windowsBytes.get(char))));
      if (!decoded.includes('�')) text = decoded;
    } catch { /* Preserve strings that are already valid source annotations. */ }
  }
  return text.normalize('NFC').replace(/[\u0000-\u0008\u000b\u000c\u000e-\u001f]/g,'');
}

function displayFeature(feature, fingerprint = '') {
  const total=feature.match(/^(?:([A-Za-z][A-Za-z0-9]*)\|)?(Sphingolipid total|[1-4]-chain total)(?: (O-|P-))?(?: O(\d+))? · (.+)$/);
  if(total) {
    const [,cls,scaffold,linkage='',oxygen='',coordinate]=total;
    const suffix=oxygen?';O'+oxygen:'';
    return cls ? cls+' '+linkage+coordinate+suffix : linkage+coordinate+suffix+' ('+scaffold.toLowerCase().replace(/ total$/,'')+')';
  }
  if ((fingerprint === 'S2' && feature.includes('|')) || methodFamily(feature) === 'molecular') {
    const [cls,...chains] = feature.split('|');
    return cls + ' ' + chains.map(chain=>chain.replace(/^[AB](?=\d)/,'')).join(chains.some(chain=>chain.startsWith('B'))?'/':'_');
  }
  return feature.replaceAll('|',' · ');
}
function methodFamily(feature) {
  return /\|[AB]\d/.test(feature) ? 'molecular' : 'other';
}

function cell(tag, text, className) {
  const element = document.createElement(tag);
  element.textContent = readableText(text);
  if (className) element.className = className;
  return element;
}

function targetLabel(target) {
  const [taxon, ...parts] = target.split('|');
  const species = {9606: 'Human', 10090: 'Mouse'}[taxon];
  return readableText(species ? parts.join(' · ') + ' · ' + species : parts.join(' · ') || target);
}

function renderTable(table, headings, rows) {
  table.replaceChildren();
  const header = table.createTHead().insertRow();
  for (const heading of headings) {
    const th = cell('th', heading);
    th.scope = 'col';
    header.append(th);
  }
  const body = table.createTBody();
  for (const values of rows) {
    const row = body.insertRow();
    for (const value of values) {
      if (value instanceof HTMLElement) row.insertCell().append(value);
      else row.append(cell('td', value));
    }
  }
}

export function setupAnalysis({getUpload, downloadRows}) {
  const output = id('query-output');
  const summary = id('query-output-summary');
  const status = id('query-output-status');
  const evidence = id('query-feature-evidence');
  const link = id('query-export');
  const study = id('atlas-study');
  const profile = id('atlas-profile');
  const reference = id('reference-study');
  const method = id('reference-method');
  const uploadButton = id('run-upload');
  const tabList = id('explorer-fingerprint-tabs');
  const fingerprintTabs = [...tabList.querySelectorAll('[role="tab"]')];
  const fingerprints = [...method.options].map(option => [option.textContent, option.value]);
  const familyNames = {
    S1:'Lipid species (sum composition)', S2:'Lipid molecular species',
    C1:'Lipid class abundance', F1:'Pool across classes', A1:'Compare by class'
  };
  const featureClass = id('atlas-feature-class');
  const similarityMode = id('atlas-similarity-mode');
  const chainLevel=id('atlas-chain-level');
  const chainGrouping=id('atlas-chain-grouping');
  const chainCache=new Map();
  const chainDetailCache=new Map();
  const isChain=()=>['F1','A1'].includes(method.value);
  const chainConfig=()=>chainLevel.value+'-'+(method.value==='A1'?'class':'pooled')+'-'+chainGrouping.value;
  const selectedMethodLabel=()=>isChain() ? [chainLevel.selectedOptions[0].textContent,method.selectedOptions[0].textContent,
    chainGrouping.selectedOptions[0].textContent].join(' · ') : method.selectedOptions[0].textContent;
  const chainMemberCache=new Map();
  const rankingRequests=new Map(),savedRankingRequests=new Map(),pairRequests=new Map(),nameRequests=new Map();
  const remember=(cache,key,load)=>{if(!cache.has(key))cache.set(key,Promise.resolve().then(load).catch(error=>{cache.delete(key);throw error}));return cache.get(key)};
  const sharedResults=()=>parent!==window?parent.LCMAtlasResults:null;
  async function legacyPair(query, referenceID) {
    const config=(isChain()?chainConfig():method.value)+'|'+similarityMode.value;
    return remember(pairRequests,JSON.stringify([query.id,referenceID,config]),async()=>{
      if(sharedResults()?.detail)return sharedResults().detail(query.id,referenceID,config);
      const reply=await fetch('/api/legacy/detail?query='+encodeURIComponent(query.id)+'&reference='+encodeURIComponent(referenceID)+'&configuration='+encodeURIComponent(config));
      const data=await reply.json();if(!reply.ok)throw new Error(data.error||'Comparison unavailable');return data;
    });
  }

  async function chainMembers(query) { return {};
  }
  async function chainDetails(query,referenceID) { const d=await legacyPair(query,referenceID);return {...d,members:d.members||[{},{}]};
  }
  const compositionCache = new Map();
  const compositionFeatureCache = new Map();
  let currentComposition = {};
  let fullPercentageRows = {};
  const fullPercentageCache = new Map();
  let currentPoolFeatures = null;
  let activeScoreMode = 'abundance';
  let currentFeatureRows = [];
  let quantitativeRows = {};
  let quantitativeMeta = {};
  let originalNames = {query:{},reference:{}};
  const displayMode = id('atlas-display-mode');
  const amountScale = id('atlas-amount-scale');
  let amountScaleValue = 'raw';
  const featureSort = id('atlas-feature-sort');
  const amountCache = new Map();
  const nameCache = new Map();
  let currentRanking = [];
  let profileResultController = null;
  let uploadResultMap = null;
  let currentQuery;
  let activeReferenceID;
  let featureEpoch = 0;
  let activeFingerprintTab = fingerprintTabs[0];
  let explorerMethod = 'S1';
  let uploadMethod = 'S1';
  let profiles = [];
  let atlasIdentity = ''; let atlasCount=''; let standardCount='';
  let studyAvailability = null;
  let localEngine = false;
  let analysisConfiguration = null;
  let configurationError = '';
  const resultCache = new Map();
  let studies = [];
  let requestedStudy = publicStudy;
  let profileRequest = 0;
  let acceptedWarnings = false;
  let view = '';
  let epoch = 0;
  let busy = false;
  let profileSelectionEpoch = 0;

  function showInput(next) {
    const changed = view !== next;
    if (changed) clear();
    view = next;
    updateFingerprintOptions();
    if (changed && view === 'explore') { renderStudies(); return; }
    if (view === 'explore' && !profile.value && study.value) updateProfiles();
    else {
      updateReferenceOptions();
    }
  }

  function clear() {
    id('shared-profile-results')?.remove();
    profileResultController = null;

    uploadResultMap = null;
    epoch++;
    busy = false;
    acceptedWarnings = false;
    uploadButton.disabled = !getUpload();
    uploadButton.textContent = 'Analyze CSV';
    output.hidden = true;
    for(const name of ['profile-ranking-overview','lipid-reference-picker'])if(id(name))id(name).hidden=true;
    summary.hidden = true;
    evidence.open = false;
    evidence.hidden = true;
    id('atlas-result-layout').hidden = true;
    id('atlas-comparison-details').hidden = true;
    id('atlas-reference-filter').value = '';
    featureEpoch++;
    link.hidden = true;
    id('query-issues').replaceChildren();
  }

  function fill(select, options, preferred = select.value) {
    select.replaceChildren(...options.map(([label, value]) => new Option(readableText(label), value)));
    if (options.some(([, value]) => value === preferred)) select.value = preferred;
  }

  function sourceName(source) {
    return readableText((parent!==window?parent.LCMDisplay?.source(source):null)||studies.find(item => item.sourceId === source)?.name||source.replaceAll('_', ' '));
  }

  function queryProfile() {
    if (view !== 'explore' || !profile.value) return undefined;
    return profiles.find(item => item.source === study.value && item.id === profile.value) ??
      (!profiles.length && study.value === publicStudy ? {name: profile.value} : undefined);
  }

  function updateFingerprintOptions() {
    const isExplorer = view === 'explore';
    const pane = id('explorer-fingerprint-pane');
    tabList.hidden = !isExplorer;
    if (isExplorer) {
      pane.setAttribute('role', 'tabpanel');
      pane.setAttribute('aria-labelledby', activeFingerprintTab.id);
    } else {
      pane.removeAttribute('role');
      pane.removeAttribute('aria-labelledby');
    }
    const allowed = activeFingerprintTab.dataset.fingerprints.split(' ');
    fill(method, isExplorer ? fingerprints.filter(([, value]) => allowed.includes(value)).map(([, value]) => [familyNames[value], value]) : fingerprints.map(([label,value])=>[value==='F1'?'Chain composition — Pool across classes':value==='A1'?'Chain composition — Compare by class':label,value]),
      isExplorer ? explorerMethod : uploadMethod);
    if (isExplorer) explorerMethod = method.value;
    method.disabled = false;
    id('atlas-chain-controls').hidden = !isChain();
    id('reference-method-label').hidden = method.options.length === 1;
    id('reference-method-caption').textContent = isExplorer
      ? activeFingerprintTab === fingerprintTabs[2] ? 'Lipid class handling' : 'Structural resolution'
      : 'Fingerprint';
  }

  function refreshVisibleRanking() {
    const query = queryProfile();
    clear();
    if (query) run(query, false);
  }

  function changeFingerprintTab(tab) {
    activeFingerprintTab = tab;
    for (const button of fingerprintTabs) {
      button.setAttribute('aria-selected', String(button === tab));
      button.tabIndex = button === tab ? 0 : -1;
    }
    updateFingerprintOptions();
    renderStudies();
  }

  function updateReferenceOptions() {
    const chosen = queryProfile();
    const local = localEngine;
    const inExplorer = view === 'explore' && Boolean(chosen);
    const referencePanel = id('analysis-reference');
    referencePanel.hidden = view !== 'explore' && view !== 'upload';
    id('atlas-mode-description').textContent = {
      abundance:'Compare experimental-versus-control changes in measured amounts.',
      study:'Compare changes in Percentage relative to each study’s original measured pool.',
      matched:'Compare changes in Percentage relative to the common measurement panel of each profile pair.'
    }[similarityMode.value];
    id('reference-study-control').hidden = !local || inExplorer;
    if (referencePanel.hidden) return;
    const layer = chosen?.layer ?? 'genetic';
    if (local && !inExplorer) {
      const available = new Set(profiles.filter(item => item.layer === layer)
        .map(item => item.source));
      fill(reference, [['All eligible ' + (layer === 'drug' ? 'compound' : 'genetic') + ' studies', ''],
        ...[...available].sort((a, b) => sourceName(a).localeCompare(sourceName(b))).map(source => [sourceName(source), source])]);
    }
    id('reference-scope').textContent = inExplorer ? '' : `Atlas ${atlasCount} · fingerprint-specific reference; primary S1 Standard ${standardCount}`;
    id('reference-scope').hidden = inExplorer;
    if (inExplorer) {
      id('atlas-profile-context').textContent = chosen.comparison_subtitle || chosen.context || 'Mouse tissue · Knockout versus wild type';
      id('atlas-query-metadata').replaceChildren(profileDetails(chosen,'',{showQC:false}));
      const warning = id('atlas-query-warning');
      warning.replaceChildren();const qc=cell('span','QC: '+qcLabel(chosen.details?.QC||'unknown')+(/Observed lipid membership/.test(chosen.metadata_warning||'')?' · Coverage varies':''));const help=cell('details','','compact-context-help');const question=cell('summary','?');question.setAttribute('aria-label','About query QC and measurement coverage');help.append(question,cell('p',chosen.metadata_warning||'QC evidence and sample independence are documented in the source study.'));warning.append(qc,help);
      warning.hidden = !chosen.metadata_warning;
    }
  }

  async function connectAtlas() {
    const [index, availability, metadata] = await Promise.all([
      readResultJSON('explorer-results/index.json'),
      readResultJSON('explorer-results/study-availability.json.gz'),
      readResultJSON('comparison-metadata.json')
    ]);
    if (index.atlas_sha256 !== availability.atlas_sha256) throw new Error('The study availability index belongs to another atlas.');
    if (index.atlas_sha256 !== metadata.atlas_sha256 || index.profiles.some(item => !metadata.profiles[item.id])) {
      throw new Error('Comparison descriptions do not match this atlas. Please refresh the page.');
    }
    profiles = index.profiles.map(item => ({...item, ...metadata.profiles[item.id]}));
    atlasIdentity = index.atlas_sha256; const summary=await readResultJSON('/api/summary');atlasCount=summary.profiles;standardCount=summary.reference_layers.formal;
    studyAvailability = availability;
    try{analysisConfiguration=await loadAnalysisConfiguration();}
    catch(error){configurationError=error.message;}
    id('upload-processing-note').textContent=analysisConfiguration?.mode==='server'
      ? 'Server analysis · Your CSV is sent to the LCM analysis service when you select Analyze CSV.'
      : analysisConfiguration?.mode==='browser' ? 'Browser analysis · Your CSV stays on your device.' : configurationError;
    for (const field of ['home-search', 'explore-search']) id(field).placeholder = 'Study, gene, context or accession';
    if (onMac) {
      try {
        const reply = await fetch('/api/atlas-profiles');
        localEngine = reply.ok;
        if (localEngine) id('upload-processing-note').textContent='Local server analysis · Your CSV is processed by the LCM service on this computer.';
      } catch { localEngine = false; }
    }
    updateFingerprintOptions();
    renderStudies();
  }

  function availabilitySetting() {
    return (isChain() ? 'chain:'+chainConfig() : method.value || 'S1')+'|'+similarityMode.value;
  }

  function renderStudies() {
    const term = id('explore-search').value.trim().toLowerCase();
    const profileMatches = new Set(profiles.filter(item => [item.target, item.context, item.id, item.comparison_label]
      .join(' ').toLowerCase().includes(term)).map(item => item.source));
    const setting = availabilitySetting();
    const eligible = studyAvailability ? studies.filter(item => studyAvailability.sources[item.sourceId]?.[setting] > 0) : [];
    const visible = eligible.filter(item => studyMatches(item, term) || profileMatches.has(item.sourceId));
    const preferred = visible.some(item => item.sourceId === requestedStudy) ? requestedStudy : study.value;
    fill(study, visible.map(item => [item.name, item.sourceId]), preferred);
    if (!visible.length) study.disabled = true;
    else study.disabled = false;
    id('explore-count').textContent = visible.length + ' of ' + eligible.length + ' available studies';
    return updateProfiles();
  }

  async function updateProfiles() {
    const previousProfile = profile.value;
    const request = ++profileRequest;
    if (view === 'explore') clear();
    const selected = studies.find(item => item.sourceId === study.value);
    const status = id('atlas-availability');
    const fields = id('atlas-query-fields');
    const exampleAction = id('online-example-action');
    exampleAction.hidden = true;
    fields.hidden = true;
    fill(profile, []);
    const context = id('atlas-study-context');
    const links = id('atlas-study-links');
    links.replaceChildren();
    context.textContent = '';
    if (!selected) {
      status.textContent = studyAvailability ? 'No studies with scoreable comparisons match these settings. Change the search or comparison settings. All source records are available in Datasets.' : 'Loading available studies…';
      updateReferenceOptions();
      return;
    }
    const count = selected.experimentalProfiles;
    context.textContent = [count ? count + (count === 1 ? ' experimental profile' : ' experimental profiles') : 'Disease source · outside the experimental atlas', ...selected.accessions].join(' · ');
    selected.sourceLinks.forEach((url, index) => {
      const label = selected.sourceLinks.length === 1 ? 'Original source ↗' : 'Original source ' + (index + 1) + ' ↗';
      const link = cell('a', label);
      link.href = url;
      links.append(link);
    });
    if (selected.interactive) {
      const detail = cell('a', 'Bone marrow measurement detail');
      detail.href = '#study-detail';
      links.append(detail);
    }
    const inStudy = profiles.filter(item => item.source === study.value);
    if (inStudy.length) {
      const setting = availabilitySetting();
      const preferred = inStudy.some(item => item.id === previousProfile) ? previousProfile
        : inStudy.find(item => studyAvailability?.profiles[item.id]?.[setting] > 0)?.id;
      fill(profile, inStudy.map(item => [comparisonLabel(item), item.id]), preferred);
      fields.hidden = false;
      status.textContent = '';
    } else if (selected.interactive && !profiles.length && view === 'explore') {
      status.textContent = 'Loading released profiles…';
      updateReferenceOptions();
      try {
        const released = await loadOpenRankings();
        if (request !== profileRequest) return;
        fill(profile, Object.keys(released).map(name => [name, name]), 'Bone marrow');
        fields.hidden = false;
        status.textContent = '';
      } catch (error) {
        if (request !== profileRequest) return;
        status.textContent = error.message;
      }
    } else if (selected.interactive && !profiles.length) {
      status.textContent = '';
    } else if (count) {
      status.textContent = 'Online comparison unavailable for this study. The measurements have not been cleared for hosting.';
      exampleAction.hidden = profiles.length > 0;
    } else status.textContent = 'Source record available.';
    updateReferenceOptions();
    if (view === 'explore') refreshVisibleRanking();
  }

  function action(label, handler) {
    const button = cell('button', label);
    button.type = 'button';
    button.className = 'text-button';
    button.addEventListener('click', handler);
    return button;
  }

  function featureLipidClass(name) {
    if (method.value === 'C1') return name;
    if(isChain() && method.value!=='A1')return '';
    return name.includes('|') ? name.split('|')[0] : name.match(/^([A-Za-z][A-Za-z0-9]*) /)?.[1] ?? '';
  }

  function showFeatureRows(rows, detail = '') {
    currentFeatureRows = rows;
    evidence.hidden = false;
    evidence.open = true;
    id('query-feature-status').textContent = rows.length ? detail : 'No supported features for this comparison.';
    const classes = [...new Set(rows.map(row => featureLipidClass(row[0])).filter(Boolean))].sort();
    const selected = featureClass.value;
    fill(featureClass, [['All classes',''], ...classes.map(cls => [lipidGroupLabel(cls),cls])], selected);
    id('atlas-feature-class-control').hidden = method.value === 'C1' || classes.length === 0;
    if (method.value === 'C1') featureClass.value = '';
    renderFeatures();
  }

  function renderFeatures() {
    const rows = currentFeatureRows.filter(row => method.value === 'C1' || !featureClass.value || featureLipidClass(row[0]) === featureClass.value);
    const order = {
      magnitude:(a,b)=>Math.max(Math.abs(b[1]),Math.abs(b[2]))-Math.max(Math.abs(a[1]),Math.abs(a[2])),
      query:(a,b)=>b[1]-a[1], reference:(a,b)=>b[2]-a[2],
      name:(a,b)=>displayFeature(a[0],method.value).localeCompare(displayFeature(b[0],method.value),'en',{numeric:true})
    }[featureSort.value];
    rows.sort(order);
    const groupAvailability = mode => [0,1].map(side=>rows.some(([key])=>
      measurementValues(key,mode).slice(side*2,side*2+2).some(Number.isFinite)));
    const amountAvailability=groupAvailability('amount');
    const sharedAvailability=groupAvailability('percentage');
    const fullAvailability=groupAvailability('study-percentage');
    const hasAmounts=amountAvailability.some(Boolean),hasPercent=sharedAvailability.some(Boolean),hasStudyPercent=fullAvailability.some(Boolean);
    displayMode.querySelector('[value="amount"]').disabled = !hasAmounts;
    displayMode.querySelector('[value="percentage"]').disabled = !hasPercent;
    displayMode.querySelector('[value="study-percentage"]').disabled = !hasStudyPercent;
    if ((displayMode.value==='amount'&&!hasAmounts)||(displayMode.value==='percentage'&&!hasPercent)||
        (displayMode.value==='study-percentage'&&!hasStudyPercent)) displayMode.value='response';
    const sideNames=['Query','Reference'];
    const missingAmountSides=sideNames.filter((_,side)=>!amountAvailability[side]);
    const missingNote=missingAmountSides.length?missingAmountSides.join(' and ')+ ' amounts unavailable; similarity uses log₂ changes.':'';
    let quantityNote;
    if(displayMode.value==='response') quantityNote=missingNote;
    else if(['percentage','study-percentage'].includes(displayMode.value)) {
      const supported=displayMode.value==='study-percentage'?fullAvailability:sharedAvailability;
      quantityNote='Mean per-sample Percentage (%).';
      const missing=sideNames.filter((_,side)=>!supported[side]);
      if(missing.length)quantityNote+=' '+missing.join(' and ')+': Percentage unavailable.';
    } else {
      quantityNote=sideNames.map((side,i)=>amountAvailability[i]
        ? side+': '+(i===0?quantitativeMeta.queryUnit??'source units':quantitativeMeta.referenceUnit??'source units')+'.'
        : side+': amounts unavailable.').join(' ');
    }
    id('atlas-quantitation-note').textContent=quantityNote;
    id('atlas-quantitation-help').hidden=!quantityNote;
    id('atlas-amount-scale-control').hidden=displayMode.value!=='amount';
    id('atlas-denominator-details').hidden=!['percentage','study-percentage'].includes(displayMode.value);
    const units=['percentage','study-percentage'].includes(displayMode.value)?'Percentage (%)':'Amount';
    const headings=displayMode.value==='response'
      ? ['Feature','Query log₂ fold change','Reference log₂ fold change']
      : ['Feature','Query Ctrl '+units,'Query Exp '+units,'Reference Ctrl '+units,'Reference Exp '+units,
        'Query log₂ fold change','Reference log₂ fold change'];
    renderTable(id('query-feature-table'),headings,rows.map(([feature,q,r])=>
      displayMode.value==='response' ? [displayFeature(feature,method.value),number(q),number(r)] :
      [displayFeature(feature,method.value),...measurementValues(feature).map(v=>measurementNumber(v)),number(q),number(r)]));
    showFeaturePlot(rows);
    renderTable(id('atlas-original-names'),['Harmonized feature','Query original annotations','Reference original annotations'],
      rows.map(([key])=>[displayFeature(key,method.value),(originalNames.query[key]??[]).join('; ') || 'Derived feature / original mapping unavailable',
        (originalNames.reference[key]??[]).join('; ') || 'Derived feature / original mapping unavailable']));
    const heatmap = id('atlas-feature-heatmap');
    heatmap.hidden = method.value !== 'A1' || !rows.length;
    heatmap.replaceChildren();
    if (!heatmap.hidden) {
      const table = document.createElement('table');
      renderTable(table, ['Lipid class × chain composition','Query log₂ fold change','Reference log₂ fold change'],
        rows.map(([feature,q,r]) => [displayFeature(feature,method.value),number(q),number(r)]));
      for(const row of table.tBodies[0].rows) {
        [...row.cells].slice(1).forEach((cell,index) => {
          const value=rows[row.sectionRowIndex][index+1];
          cell.style.background=value>=0?'rgba(178,24,43,'+Math.min(.7,Math.abs(value)/5)+')':
            'rgba(33,102,172,'+Math.min(.7,Math.abs(value)/5)+')';
        });
      }
      heatmap.append(cell('h4','Chain-composition response heatmap'),table);
    }
  }

  function setDenominatorInfo(query,reference,shared) {
    id('atlas-denominator-description').textContent='Full panel: Query '+(query??'NA')+' · Reference '+(reference??'NA')+' · Shared panel: '+shared+' features';
  }

  function measurementValues(key, mode=displayMode.value) {
    if (mode==='study-percentage') {
      if(Object.hasOwn(fullPercentageRows,key))return fullPercentageRows[key];
      const row=currentComposition[key];
      return row ? row.slice(5,9) : Array(4).fill(null);
    }
    const values=quantitativeRows[key]??Array(8).fill(null);
    return (mode==='percentage'?[2,3,6,7]:[0,1,4,5]).map(index=>values[index]??null);
  }

  function showFeaturePlot(rows) {
    const plot=id('query-feature-plot');
    plot.replaceChildren();
    plot.hidden=!rows.length;
    if(!rows.length)return;
    const isResponse=displayMode.value==='response';
    const isPercent=['percentage','study-percentage'].includes(displayMode.value);
    const labels=isResponse?['Query','Reference']:['Query Ctrl','Query Exp','Reference Ctrl','Reference Exp'];
    const colors=isResponse?['query','reference']:['query control','query','reference control','reference'];
    const vectors=rows.map(([feature,q,r])=>isResponse?[q,r]:measurementValues(feature));
    const isLog=displayMode.value==='amount'&&amountScaleValue==='log';
    // Do not draw a legend, track or value column for an entirely unavailable series.
    const series=labels.map((_,i)=>i).filter(i=>vectors.some(values=>Number.isFinite(values[i])));
    const key=cell('div','');key.className='chart-key';
    series.forEach(i=>{const span=cell('span',labels[i]);span.className=colors[i];key.append(span);});
    plot.append(key);
    const responseMax=Math.max(.001,...vectors.flat().filter(Number.isFinite).map(Math.abs));
    const queryValues=vectors.flatMap(v=>v.slice(0,2)).filter(Number.isFinite);
    const referenceValues=vectors.flatMap(v=>v.slice(2)).filter(Number.isFinite);
    const queryMax=isPercent?100:Math.max(0,...queryValues);
    const referenceMax=isPercent?100:Math.max(0,...referenceValues);
    const logRanges=[queryValues,referenceValues].map(logAmountRange);
    const axis=cell('p',isResponse?scoreModeNames[activeScoreMode]+' · log₂ fold change · '+number(-responseMax,1)+' to '+number(responseMax,1):
      isPercent?'Percentage · 0–100%':isLog?'Log₁₀ scale':'Raw scale');
    plot.append(axis);
    const bars=cell('div','');bars.className='atlas-paired-bars';
    if(displayMode.value==='amount'){
      const ranges=isLog?logRanges:[queryValues,referenceValues].map(values=>values.length?{lower:0,upper:Math.max(...values)>0?Math.max(...values):1}:null);
      if(isLog)bars.classList.add('log-bar-chart');
      bars.append(amountBarAxes(ranges,isLog));
    }
    rows.forEach(([feature],rowIndex)=>{
      const row=cell('div','');row.className='atlas-paired-row';
      const name=cell('span',displayFeature(feature,method.value));
      name.title='Query originals: '+(originalNames.query[feature]??[]).join('; ')+' | Reference originals: '+(originalNames.reference[feature]??[]).join('; ');
      row.append(name);
      const tracks=cell('div','');
      series.forEach(i=>{
        const value=vectors[rowIndex][i],valid=Number.isFinite(value);
        const onLogAxis=valid&&value>0;
        const track=cell('div','');track.className='feature-track';
        if(valid)track.dataset.value=String(value);
        track.dataset.series=labels[i].startsWith('Reference')?'Reference':'Query';
        track.dataset.group=labels[i];
        track.classList.toggle('unsigned',!isResponse);
        track.classList.toggle('is-missing',!valid);
        track.classList.toggle('log-bar-excluded',isLog&&valid&&!onLogAxis);
        if(valid&&(!isLog||onLogAxis)) {
          const bar=cell('span','');bar.className=labels[i].endsWith('Ctrl')?'control':'';
          const max=(isResponse?responseMax:i<2?queryMax:referenceMax)||1;
          bar.style.insetInlineStart=isResponse?(50+Math.min(0,50*value/max))+'%':'0%';
          bar.style.width=(isLog?100*(Math.log10(value)-logRanges[i<2?0:1].low)/(logRanges[i<2?0:1].high-logRanges[i<2?0:1].low):Math.abs((isResponse?50:100)*value/max))+'%';
          track.append(bar);
        }
        track.title=labels[i]+' '+(valid?(isResponse?number(value):measurementNumber(value)): 'NA — unavailable')+(isLog&&valid&&!onLogAxis?' — not plotted on log axis':'');
        tracks.append(track);
      });
      const values=cell('div','');values.className='atlas-paired-values';
      series.forEach(i=>values.append(cell('span',isResponse?number(vectors[rowIndex][i]):measurementNumber(vectors[rowIndex][i],3,true))));
      row.append(tracks,values);bars.append(row);
    });
    plot.append(bars);
  }

  function logAmountRange(values) {
    const positive=values.filter(value=>Number.isFinite(value)&&value>0);
    if(!positive.length)return null;
    const min=Math.min(...positive),max=Math.max(...positive);
    let low=Math.floor(Math.log10(min))-1,high=Math.ceil(Math.log10(max));
    if(10**low===0)low=Math.log10(min);
    if(!Number.isFinite(10**high))high=Math.log10(max);
    if(low===high)high+=1;
    return {low,high,lower:10**low||min,upper:Math.min(Number.MAX_VALUE,10**high)};
  }

  function amountBarAxes(ranges,isLog) {
    const header=cell('div','');header.className='atlas-paired-row amount-bar-axes'+(isLog?' log-bar-axes':'');
    header.append(cell('span','Lipid'));
    const axes=cell('div','');
    ranges.forEach((range,side)=>{
      const row=cell('div','');row.className='log-bar-axis '+(side?'reference':'query');
      const unit=(side?quantitativeMeta.referenceUnit:quantitativeMeta.queryUnit)||'Unit not specified';
      row.append(cell('span',(side?'Reference':'Query')+' · '+unit,'log-bar-axis-title'));
      if(!range){row.append(cell('span','Amounts unavailable'));axes.append(row);return;}
      row.dataset.lower=String(range.lower);row.dataset.upper=String(range.upper);
      const ticks=cell('div','');ticks.className='log-bar-ticks';
      const positions=isLog?[...new Set([range.low,Math.floor((range.low+range.high)/2),range.high])].filter(e=>e>=range.low&&e<=range.high):[0,range.upper/2,range.upper];
      for(const coordinate of positions){
        const v=isLog?(coordinate===range.low?range.lower:coordinate===range.high?range.upper:10**coordinate):coordinate;
        const label=v===0?'0':v>=1e4||v<1e-3?v.toExponential(isLog?0:1).replace('+',''):Number(v.toPrecision(3)).toString();
        const x=isLog?100*(coordinate-range.low)/(range.high-range.low):100*v/range.upper;
        const tick=cell('span',label);tick.style.left=x+'%';
        if(x===0)tick.className='first';if(x===100)tick.className='last';ticks.append(tick);
      }
      row.append(ticks);axes.append(row);
    });
    header.append(axes,cell('span','Amount'));return header;
  }

  function renderProfileResults(results) {
    let rank = 0;
    const fields = ['Rank', 'Reference comparison', 'Cosine similarity', 'Shared features'];
    const cells = results.map(row => [
      row.self || row.score === null ? '—' : String(++rank), row.profile + (row.self ? ' (query)' : ''),
      row.score === null ? 'Unscored' : number(row.score), String(row.shared_features ?? row.rows.length)
    ]);
    renderTable(id('query-rankings'), fields, cells.map((row, index) => [
      row[0], action(row[1], () => {
        const result = results[index];
        if(uploadResultMap){selectReference(result.reference_id);return;}
        quantitativeRows=result.quantities??{};
        quantitativeMeta=result.units??{};
        const record=profiles.find(item=>item.id===result.reference_id);
        id('atlas-comparison-details').hidden=!record;
        if(record)id('atlas-pair-metadata').replaceChildren(profileDetails(record,'Reference'));
        id('query-feature-status').textContent=result.score===null?'Unscored · '+result.status.replaceAll('_',' '):'';
        currentComposition=result.compositionRows??{};
        fullPercentageRows={};
        setDenominatorInfo(...(result.poolCounts??[null,null]),result.rows.length);
        showFeatureRows(result.features ?? result.rows,
          result.score===null?'Unscored · '+result.status.replaceAll('_',' '):row[1]);
      }), row[2], row[3]
    ]));
    link.hidden = false;
    link.href = '#query-output';
    link.textContent = 'Download ranking CSV ↓';
    link.onclick = event => {
      event.preventDefault();
      downloadRows('LCM-profile-ranking.csv', [[...fields,'Reference profile ID','Scoring status','Similarity mode'], ...cells.map((row,i)=>[...row.slice(0,2),results[i].score??'',row[3],results[i].reference_id??'',results[i].status??'',scoreModeNames[activeScoreMode]])]);
    };
    id('query-rankings').querySelector('tbody button')?.click();
  }

  function showPublicResults({results, matched, repeats, total, unmatched, mode,processing,validation,query_QC,warnings:apiWarnings}) {
    activeScoreMode=mode;
    const scored = results.filter(row => row.score !== null && !row.self).length;
    const issues = id('query-issues');
    const warnings = [...(validation?.warnings??[]),...(apiWarnings??[])];
    if(query_QC)warnings.push('Query biological QC: '+qcLabel(query_QC.status)+';signal evidence: '+query_QC.signal_tier+'. '+qcText(query_QC.reason));
    if (repeats) warnings.push(repeats + ' duplicate annotation(s) excluded. Use one row per lipid species.');
    if (unmatched.length) warnings.push(unmatched.length + (isChain()?' annotation(s) cannot provide the selected chain-composition features. Check structural resolution and supported shorthand. Examples: ':' annotation(s) are unsupported by this structural view. Check spelling and structural level. Examples: ') + unmatched.slice(0, 5).join(', ') + '.');
    const longest = Math.max(0, ...results.map(row => row.shared_features||0));
    const unsupported=results.filter(row=>['reference_panel_statistics_unavailable','shared_panel_statistics_unavailable'].includes(row.status)).length;
    if(unsupported)warnings.push(unsupported+' reference profiles lack an exact summary for this measurement panel. They are unscored; no approximate pooling is used.');
    const reason=results.find(row=>row.status==='baseline_quantities_unavailable'||row.status==='molar_pool_unavailable')?.status;
    if(reason)warnings.push('Some reference profiles lack the quantities or composition summaries required for this mode.');
    if (!scored) warnings.push('No reference profile has a score. The largest supported shared panel has '+longest+' features. Review the input annotations, quantity scale and selected mode.');
    issues.replaceChildren(...warnings.map(message => cell('li', message)));
    status.textContent = scored+' of '+results.length+' reference profiles scored.';
    id('query-method-detail').textContent = selectedMethodLabel()+' · '+scoreModeNames[mode]+' · Versioned reference'+(processing==='server'?' · Server analysis':'');
    id('atlas-result-layout').hidden=false;
    id('atlas-result-layout').classList.add('upload-comparison');
    id('atlas-full-ranking').hidden=true;
    id('atlas-full-ranking').open=false;
    uploadResultMap=new Map(results.map(row=>[row.reference_id,row]));
    currentRanking=results;
    activeReferenceID=results.find(row=>row.score!==null)?.reference_id??results[0]?.reference_id;
    id('atlas-rank-label').textContent=selectedMethodLabel()+' · '+scoreModeNames[mode];
    renderReferenceCards();
    renderProfileResults(results);
  }

  async function showUploadReference(result) {
    const upload=getUpload();if(upload){
      const options={...upload.options,configuration:(isChain()?chainConfig():method.value)+'|'+similarityMode.value,species:id('legacy-species').value,direction:id('legacy-direction').value,reference_mode:id('legacy-reference').value};
      const reply=await fetch('/api/legacy/upload-pair',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({csv:upload.text,options,reference_id:result.reference_id})});
      const detail=await reply.json();if(!reply.ok){id('query-feature-status').textContent=detail.error;return;}
      result={...result,rows:detail.features,quantities:detail.amounts,compositionRows:Object.fromEntries(detail.composition.map(x=>[x[0],x])),units:detail.units,poolCounts:detail.original_pool_features};
    }
    const record=profiles.find(item=>item.id===result.reference_id);
    renderReferenceCards();
    id('atlas-pair-title').textContent='Uploaded query vs '+comparisonTarget(record);
    id('atlas-pair-context').textContent=comparisonLabel(record)+' · '+sourceName(record.source);
    id('atlas-pair-score').textContent=result.score===null?'Unscored':number(result.score);
    id('atlas-pair-support').textContent=result.shared_features+' shared features · minimum '+result.minimum_features;
    id('atlas-pair-warning').textContent='';
    id('atlas-pair-warning').hidden=true;
    id('atlas-comparison-details').hidden=false;
    id('atlas-pair-metadata').replaceChildren(profileDetails(record,'Reference'));
    quantitativeRows=result.quantities;
    quantitativeMeta=result.units;
    currentComposition=result.compositionRows;
    fullPercentageRows={};
    originalNames={query:{},reference:{}};
    setDenominatorInfo(...result.poolCounts,result.rows.length);
    showFeatureRows(result.rows,result.score===null?'Unscored · '+scoringReason(result.status):result.shared_features+' shared features');
  }

  let openRankings;
  async function loadOpenRankings() {
    if (!openRankings) {
      const reply = await fetch('cers2-rankings.json?v=1');
      if (!reply.ok) throw new Error('Precomputed rankings could not load.');
      openRankings = (await reply.json()).rankings;
    }
    return openRankings;
  }

  function showWithinStudy(results, chosen) {
    const scored = results.filter(row => row.score !== null).length;
    status.textContent = chosen.name + ' · ' + scored + ' of ' + results.length + ' reference profiles scored.';
    const description = method.value === 'S1' ? 'Within-study profile comparison' : 'Exploratory within-study comparison';
    id('query-method-detail').textContent = method.selectedOptions[0].textContent + ' · ' + description + ' · Exploratory profile comparison';
    if (!scored) id('query-issues').append(cell('li', 'No references meet the shared-feature requirements for this fingerprint.'));
    id('atlas-result-layout').hidden=false;
    id('atlas-result-layout').classList.add('upload-comparison');
    id('atlas-full-ranking').hidden=false;
    id('atlas-full-ranking').open=true;
    renderProfileResults(results);
  }

  async function readLocalFeatures(token, target) {
    const requested = epoch;
    evidence.hidden = false;
    evidence.open = true;
    id('query-feature-table').replaceChildren();
    id('query-feature-plot').hidden = true;
    id('query-feature-status').textContent = 'Loading paired features…';
    try {
      const reply = await fetch('/api/table/' + encodeURIComponent(token) +
        '/selected_fingerprint_feature_contributions?target=' + encodeURIComponent(target));
      const data = await reply.json();
      if (!reply.ok) throw new Error(data.error);
      if (epoch !== requested) return;
      id('query-feature-status').textContent = 'Showing ' + data.rows.length + ' of ' + data.total_rows + ' matched features.';
      const pairs = data.rows.map(row => [row.feature, row.query_response, row.reference_response_or_kernel_projection]);
      const profileById = new Map(profiles.map(item => [item.id, item]));
      const referenceProfile = row => {
        const item = profileById.get(row.reference_id);
        return item ? [sourceName(item.source), comparisonLabel(item), row.reference_id].filter(Boolean).join(' · ') : row.reference_id;
      };
      showFeaturePlot(pairs.map(([feature, query, ref], i) => [feature + ' · ' + data.rows[i].reference_id, query, ref]));
      renderTable(id('query-feature-table'), ['Reference profile', 'Feature', 'Query log₂ fold change', 'Reference log₂ fold change'],
        pairs.map(([feature, query, ref], i) => [referenceProfile(data.rows[i]), feature, number(query), number(ref)]));
    } catch (error) {
      if (epoch === requested) id('query-feature-status').textContent = error.message;
    }
  }

  async function readFullPercentages(query,fingerprint,referenceID) {return (await legacyPair(query,referenceID)).fullPercentage;
  }

  async function readCompositionFeatures(query,fingerprint,referenceID) {const d=await legacyPair(query,referenceID);return {...d,features:d.composition};
  }

  async function readAtlasRanking(query,fingerprint,referenceID,mode=similarityMode.value) {
    if(referenceID) {const d=await legacyPair(query,referenceID);return {features:d.features,pair:d.pair};}
    const config=(isChain()?chainConfig():fingerprint)+'|'+mode;
    return remember(rankingRequests,JSON.stringify([query.id,config]),async()=>{
      if(sharedResults()?.load){const entry=await sharedResults().load(query.id,config);return {rows:entry.data.rows,fingerprint,mode};}
      // Direct classic links also load each saved query once, not once per tab.
      const saved=await remember(savedRankingRequests,query.id,async()=>{
        const reply=await fetch('/api/legacy/cached-rankings?'+new URLSearchParams({query:query.id}));
        const data=await reply.json();if(!reply.ok)throw Error(data.error||'Saved rankings unavailable');return data;
      });
      if(saved.results?.[config])return {rows:saved.results[config].rows,fingerprint,mode};
      let reply;for(let attempt=0;;attempt++){
        reply=await fetch('/api/legacy/ranking?'+new URLSearchParams({query:query.id,configuration:config}));
        if(reply.status!==429||attempt>=2)break;
        await new Promise(resolve=>setTimeout(resolve,Math.min(60,Math.max(1,Number(reply.headers.get('Retry-After'))||2))*1000));
      }
      const data=await reply.json();if(!reply.ok)throw Error(data.error||'Ranking unavailable');return {rows:data.rows,fingerprint,mode};
    });
  }

  function renderReferenceCards() {
    const term=id('atlas-reference-filter').value.trim().toLowerCase();
    const lookup=new Map(profiles.map(item=>[item.id,item]));
    let rank=0;
    const cards=[];
    for(const row of currentRanking) {
      const record=lookup.get(row.reference_id);
      const position=row.score===null ? '—' : String(++rank);
      const title=comparisonTitle(record);
      const context=sourceName(record.source);
      if(![title,context,record.comparison_subtitle,record.context,record.id].join(' ').toLowerCase().includes(term))continue;
      const button=cell('button','');
      button.type='button';
      button.className='reference-choice';
      button.dataset.referenceId=row.reference_id;
      button.setAttribute('aria-pressed',String(row.reference_id===activeReferenceID));
      const positionLabel=cell('span',position);
      positionLabel.className='rank-position';
      const supportLabel=cell('small',(row.shared_features??'—')+' shared features · '+context);
      supportLabel.className='rank-support';
      button.title=comparisonLabel(record)+' · '+context;
      const description=cell('span','');
      description.className='reference-description';
      description.append(cell('span',title));
      if(record.comparison_subtitle)description.append(cell('small',record.comparison_subtitle));
      button.append(positionLabel,description,
        cell('strong',row.score===null?'Unscored':number(row.score)),supportLabel);
      button.addEventListener('click',()=>selectReference(row.reference_id));
      cards.push(button);
    }
    id('atlas-reference-cards').replaceChildren(...cards);
  }

  async function readQuantitative(query,fingerprint,referenceID) {return (await legacyPair(query,referenceID)).amounts;
  }

  async function readOriginalNames(profile) {return remember(nameRequests,profile.id,async()=>{if(sharedResults()?.names)return sharedResults().names(profile.id);const r=await fetch('/api/legacy/names?id='+encodeURIComponent(profile.id));if(!r.ok)throw Error('Source names unavailable');return r.json()});
  }

  function renderPairPicker(referenceID=activeReferenceID) {
    const panel=id('query-output');if(!panel)return;
    let picker=id('lipid-reference-picker');
    if(!picker){picker=document.createElement('section');picker.id='lipid-reference-picker';picker.className='lipid-reference-picker';picker.setAttribute('aria-label','Choose a reference comparison');(id('profile-measurement-results')||panel).prepend(picker)}
    picker.hidden=false;
    const scored=currentRanking.filter(row=>Number.isFinite(row.score));
    const selected=profiles.find(p=>p.id===referenceID);
    const sources=[...new Set(scored.map(row=>profiles.find(p=>p.id===row.reference_id)?.source).filter(Boolean))];
    const title=cell('div','','reference-picker-title');title.append(cell('h3','Reference comparison'));const help=cell('details','','compact-context-help'),question=cell('summary','?');question.setAttribute('aria-label','About reference selection');help.append(question,cell('p','The highest-scoring match is selected initially. Selecting another reference changes lipid values, while the query and ranking stay the same.'));title.append(help);picker.replaceChildren(title);

    const studyLabel=cell('label','Reference study');const studySelect=cell('select','');studySelect.id='lipid-reference-study';studyLabel.htmlFor=studySelect.id;
    for(const source of sources){const option=cell('option',sourceName(source));option.value=source;studySelect.append(option)}
    studySelect.value=selected?.source||sources[0]||'';studySelect.disabled=!sources.length;studyLabel.append(studySelect);
    const comparisonLabelElement=cell('label','Reference profile');const comparisonSelect=cell('select','');comparisonSelect.id='lipid-reference-profile';comparisonLabelElement.htmlFor=comparisonSelect.id;
    for(const row of scored){const p=profiles.find(p=>p.id===row.reference_id);if(p?.source!==studySelect.value)continue;const option=cell('option',comparisonLabel(p)+' · score '+row.score.toFixed(3));option.value=p.id;comparisonSelect.append(option)}
    comparisonSelect.value=referenceID;comparisonSelect.disabled=!comparisonSelect.options.length;comparisonLabelElement.append(comparisonSelect);
    studySelect.onchange=()=>{const row=scored.find(row=>profiles.find(p=>p.id===row.reference_id)?.source===studySelect.value);if(row)profileResultController?.select(row.reference_id,false)};
    comparisonSelect.onchange=()=>profileResultController?.select(comparisonSelect.value,false);
    const fields=cell('div','','pair-reference-fields');fields.append(studyLabel,comparisonLabelElement);picker.append(fields);
    if(!scored.length)picker.append(cell('p','No scoreable reference is available for this fingerprint.'));
  }

  async function selectReference(referenceID) {
    if(uploadResultMap){activeReferenceID=referenceID;showUploadReference(uploadResultMap.get(referenceID));return;}
    const request=++featureEpoch;
    activeReferenceID=referenceID;
    renderPairPicker(referenceID);
    quantitativeRows={};
    currentComposition={};
    fullPercentageRows={};
    currentPoolFeatures=null;
    originalNames={query:{},reference:{}};
    const row=currentRanking.find(row=>row.reference_id===referenceID);
    const record=profiles.find(item=>item.id===referenceID);
    if(view!=='explore')renderReferenceCards();
    id('atlas-pair-title').textContent=comparisonLabel(currentQuery)+' vs '+comparisonLabel(record);
    id('atlas-pair-context').textContent=readableText([comparisonLabel(record),sourceName(record.source),
      record.source===currentQuery.source?'Same study':'Other study'].filter(Boolean).join(' · '));
    id('atlas-pair-metadata').replaceChildren(profileDetails(currentQuery,'Query'),profileDetails(record,'Reference'));
    id('atlas-comparison-details').hidden=false;
    const pairWarning=id('atlas-pair-warning');
    pairWarning.textContent='Query QC: '+qcLabel(currentQuery.details?.QC||'unknown')+' · Reference QC: '+qcLabel(record.details?.QC||'unknown');const help=cell('details','','compact-context-help'),question=cell('summary','?');question.setAttribute('aria-label','About profile comparison QC');help.append(question,cell('p','Profile comparisons are descriptive. Assess sample independence from the source study. Amount and percentage changes may reflect different measured lipid panels.'));pairWarning.append(help);
    pairWarning.hidden=!pairWarning.textContent;
    id('atlas-pair-score').textContent=row.score===null?'Unscored':number(row.score);
    id('atlas-pair-support').textContent=(row.shared_features??'—')+' shared features'+(row.minimum_features?' · minimum '+row.minimum_features:'');
    evidence.hidden=false;
    evidence.open=true;
    id('atlas-quantitation-note').textContent='';
    id('atlas-name-details').hidden=false;
    id('query-feature-table').replaceChildren();
    id('query-feature-plot').hidden=true;
    id('atlas-feature-heatmap').hidden=true;
    id('query-feature-status').textContent='Loading feature comparison…';
    if(row.score===null) {
      currentFeatureRows=[];
      id('atlas-name-details').hidden=true;
      id('query-feature-status').textContent='Unscored · '+({
        baseline_quantities_unavailable:'Original sample-level quantities are unavailable for this comparison.',
        molar_pool_unavailable:'The measurement scale does not support molar composition.',
        original_pool_unavailable:'The original measured pool could not be reconstructed.',
        zero_composition_response:'The selected composition has no change vector.',
        insufficient_features:'Too few shared features for this fingerprint.',
        reference_QC:'The reference is not eligible for this fingerprint.'
      }[row.status]??row.status.replaceAll('_',' '));
      return {features:[],pair:{features:[]},note:scoringReason(row.status)};
    }
    try {
      const selectedMode=activeScoreMode;
      const [detail,quantities,queryNames,referenceNames,composition,fullPercentage]=await Promise.all([
        readAtlasRanking(currentQuery,method.value,referenceID,selectedMode),readQuantitative(currentQuery,method.value,referenceID),
        readOriginalNames(currentQuery),readOriginalNames(record),
        readCompositionFeatures(currentQuery,method.value,referenceID),
        readFullPercentages(currentQuery,method.value,referenceID)]);
      if(request===featureEpoch) {
        quantitativeRows=structuredClone(quantities);
        fullPercentageRows=fullPercentage.values??{};
        currentComposition=Object.fromEntries(composition.features.map(row=>[row[0],row]));
        currentPoolFeatures=composition.original_pool_features??fullPercentage.pool_features;
        for(const [key,row] of Object.entries(currentComposition)) {
          const previous=quantitativeRows[key]??Array(8).fill(null);
          quantitativeRows[key]=[previous[0],previous[1],row[9],row[10],previous[4],previous[5],row[11],row[12]];
        }
        setDenominatorInfo(currentPoolFeatures?.[0],currentPoolFeatures?.[1],detail.features.length);
        quantitativeMeta={queryUnit:currentQuery.unit,referenceUnit:record.unit};
        originalNames={query:queryNames,reference:referenceNames};
        if(isChain() && composition.members) {
          const originals=(members,names)=>Object.fromEntries(Object.entries(members??{}).map(([key,items])=>[key,
            [...new Set(items.flatMap(item=>names[item]??[item]))]]));
          originalNames={query:originals(composition.members[0],queryNames),reference:originals(composition.members[1],referenceNames)};
        }
        showFeatureRows(detail.features,detail.features.length+' shared features');
        return detail;
      }
    } catch(error) {
      if(request===featureEpoch)id('query-feature-status').textContent=error.message;
      return {note:error.message,pair:{features:[]}};
    }
  }

  function showAtlasRanking(data, query) {
    uploadResultMap=null;
    const rows = data.rows.sort((a, b) => (b.score ?? -Infinity) - (a.score ?? -Infinity));
    const lookup = new Map(profiles.map(profile => [profile.id, profile]));
    id('atlas-result-layout').classList.remove('upload-comparison');
    activeScoreMode=data.mode??'abundance';
    currentRanking=rows;
    currentQuery=query;
    if(window.parent!==window)window.parent.postMessage({type:'LCM-atlas-ranking-result',query_id:query.id,configuration:(isChain()?chainConfig():method.value)+'|'+activeScoreMode,rows},location.origin);
    activeReferenceID=rows.find(row=>row.score!==null)?.reference_id ?? rows[0]?.reference_id;
    id('atlas-result-layout').hidden=false;
    id('atlas-rank-label').textContent=selectedMethodLabel()+' · '+scoreModeNames[activeScoreMode];
    id('atlas-full-ranking').hidden=true;
    const scored = rows.filter(row => row.score !== null).length;
    const headings = ['Rank', 'Reference target', 'Reference comparison', 'Study', 'Study relation', 'Cosine similarity', 'Shared features'];
    status.textContent = scored + ' of ' + rows.length + ' other experimental profiles scored.';
    id('query-method-detail').textContent = selectedMethodLabel() + ' · '+scoreModeNames[activeScoreMode]+' · Exploratory profile comparison';
    let rank = 0;
    const tableRows = rows.map(row => {
      const record = lookup.get(row.reference_id);
      return [row.score === null ? '—' : String(++rank), comparisonTarget(record),
        comparisonLabel(record), sourceName(record.source),
        record.source === query.source ? 'Same study' : 'Other study',
        row.score === null ? 'Unscored' : number(row.score), row.shared_features ?? '—'];
    });
    // The shared ranking is the visible table. Keep the complete rows for
    // downloads without constructing a second hidden table or reference list.
    id('query-rankings').replaceChildren();
    id('atlas-reference-cards').replaceChildren();
    id('atlas-result-layout').querySelector('.reference-list').hidden=true;
    let tabs=id('profile-result-tabs');
    if(!tabs){tabs=document.createElement('section');tabs.id='profile-result-tabs';tabs.className='profile-tabbed-results';tabs.innerHTML='<nav class="results-tabs profile-result-tablist" role="tablist" aria-label="Profile result views"><button type="button" role="tab" id="result-tab-comparison" data-profile-result-tab="comparison" aria-selected="true" aria-controls="profile-comparison-results">Ranking</button><button type="button" role="tab" id="result-tab-measurements" data-profile-result-tab="measurements" aria-selected="false" aria-controls="profile-measurement-results">Lipid values</button><button type="button" role="tab" id="result-tab-annotations" data-profile-result-tab="annotations" aria-selected="false" aria-controls="profile-annotation-results">Sources &amp; QC</button></nav><section id="profile-comparison-results" role="tabpanel" aria-labelledby="result-tab-comparison" data-profile-result-panel="comparison"></section><section id="profile-measurement-results" role="tabpanel" aria-labelledby="result-tab-measurements" data-profile-result-panel="measurements" hidden></section><section id="profile-annotation-results" role="tabpanel" aria-labelledby="result-tab-annotations" data-profile-result-panel="annotations" hidden></section>';
      const layout=id('atlas-result-layout');layout.before(tabs);id('profile-measurement-results').append(layout);
      id('profile-annotation-results').append(id('atlas-comparison-details'),id('atlas-name-details'));id('atlas-comparison-details').open=true;id('atlas-name-details').open=true;
      const choose=name=>{tabs.querySelectorAll('[data-profile-result-tab]').forEach(b=>{const active=b.dataset.profileResultTab===name;b.setAttribute('aria-selected',String(active));b.tabIndex=active?0:-1});tabs.querySelectorAll('[data-profile-result-panel]').forEach(p=>p.hidden=p.dataset.profileResultPanel!==name);if(name!=='comparison')profileResultController?.ensureDetails()};
      tabs.querySelectorAll('[data-profile-result-tab]').forEach(b=>{b.onclick=()=>choose(b.dataset.profileResultTab);b.onkeydown=e=>{const all=[...tabs.querySelectorAll('[data-profile-result-tab]')],i=all.indexOf(b);if(['ArrowLeft','ArrowRight','Home','End'].includes(e.key)){e.preventDefault();const next=e.key==='Home'?all[0]:e.key==='End'?all.at(-1):all[(i+(e.key==='ArrowLeft'?-1:1)+all.length)%all.length];next.click();next.focus({preventScroll:true})}}});
    }
    let selectedSummary=id('profile-selected-match-summary');
    if(!selectedSummary){selectedSummary=document.createElement('section');selectedSummary.id='profile-selected-match-summary';selectedSummary.className='profile-selected-match-summary';selectedSummary.setAttribute('aria-label','Selected profile comparison');const label=document.createElement('p');label.className='rv-eyebrow';label.textContent='Selected profile comparison';selectedSummary.append(label,id('atlas-pair-title').closest('.result-heading'),id('atlas-pair-warning'));id('profile-measurement-results').prepend(selectedSummary)}
    tabs.querySelector('[data-profile-result-tab="comparison"]').click();
    tabs.querySelector('[data-profile-result-tab="comparison"]').textContent='Ranking';
    let overview=id('profile-ranking-overview');
    if(!overview){overview=document.createElement('section');overview.id='profile-ranking-overview';overview.className='panel profile-ranking-overview';overview.setAttribute('aria-label','Atlas profile ranking');id('profile-comparison-results').append(overview)}
    overview.hidden=false;
    id('shared-profile-results')?.remove();const shared=document.createElement('div');shared.id='shared-profile-results';overview.replaceChildren();id('profile-measurement-results').append(shared);
    const picker=id('lipid-reference-picker');if(picker){id('profile-measurement-results').prepend(picker);picker.hidden=false;}
    let pos=0;const displayRows=rows.map(r=>{const p=lookup.get(r.reference_id);return {id:r.reference_id,rank:r.score===null?null:++pos,label:comparisonLabel(p),context:p.sample_species||'',source:sourceName(p.source),score:r.score,support:r.shared_features,status:r.status}});
    profileResultController=renderResults(shared,{kind:'profile',deferDetails:true,configuration:(isChain()?chainConfig():method.value)+'|'+activeScoreMode,referenceQC:referenceQCCounts(rows),rankingRoot:overview,description:comparisonLabel(query)+' · '+selectedMethodLabel()+' · '+scoreModeNames[activeScoreMode],definition:'Reference scope: Atlas480, excluding the query itself. This exploratory ranking includes same-study profiles and profiles that did not meet QC; The Standard reference tier is not applied. Each row is one profile ranked by signed cosine.',queryQC:query.details?.QC||query.QC_status||query.qc_status||'unknown',metrics:[[rows.length,'Atlas candidates'],[scored,'Scored'],[(()=>{const q=referenceQCCounts(rows).scored;return q.passed+' passed · '+q.failed+' not met'+(q.unknown?' · '+q.unknown+' unknown':'')})(),'Scored QC']],rows:displayRows,exportRows:rows.map((r,i)=>({rank:displayRows[i].rank,target:comparisonTarget(lookup.get(r.reference_id)),profile:displayRows[i].label,context:displayRows[i].context,source_family:lookup.get(r.reference_id).source,study_relation:lookup.get(r.reference_id).source===query.source?'Same study':'Other study',...r,reference_QC:qcLabel(r.reference_QC)})),evidence:rows.map(r=>({...r,label:sourceName(lookup.get(r.reference_id).source)+' · '+r.reference_id,support:(r.shared_features??0)+' shared · '+qcLabel(r.reference_QC)})),evidenceNote:'Complete atlas comparison. Source provenance and QC remain attached to each reference.',selected:activeReferenceID,
     select:async (rid,event)=>{if(event?.open)tabs.querySelector('[data-profile-result-tab="measurements"]').click();const d=await selectReference(rid);const p=lookup.get(rid);return {title:comparisonLabel(query)+' vs '+comparisonLabel(p),note:d?.note||sourceName(p.source),features:d?.pair?.features||[],contributions:d?.pair?.features||[]}}});
    // Names, source provenance and QC share one primary result tab.
    shared.querySelector('[data-tab="evidence"]').remove();
    id('profile-source-qc')?.remove();
    const sourceQC=shared.querySelector('[data-section="evidence"]');sourceQC.id='profile-source-qc';sourceQC.hidden=false;
    id('profile-annotation-results').append(sourceQC);
    link.hidden = false;
    link.href = '#query-output';
    link.textContent = 'Download ranking CSV ↓';
    link.onclick = event => {
      event.preventDefault();
      const fields = [...headings, 'Reference profile ID', 'Scoring status','Similarity mode'];
      const values = tableRows.map((row, i) => [...row.slice(0, 5), rows[i].score ?? '', rows[i].shared_features ?? '',
        rows[i].reference_id, rows[i].status,scoreModeNames[activeScoreMode]+' · '+selectedMethodLabel()]);
      downloadRows('LCM-atlas-profile-ranking.csv', [fields, ...values]);
    };
  }

  function localForm(upload) {
    const form = new FormData();
    const options = {...upload.options, fingerprint: method.value, reference_layer: 'genetic',similarity_mode:similarityMode.value,...(isChain()?{chain_config:chainConfig()}:{})};
    if (reference.value) options.sources = [reference.value];
    form.set('file', new Blob([upload.text], {type: 'text/csv'}), upload.name);
    form.set('options', JSON.stringify(options));
    return form;
  }

  async function postLocal(path, form) {
    const reply = await fetch(path, {method: 'POST', body: form});
    const data = await reply.json();
    if (!reply.ok) throw new Error(data.error ?? 'The local comparison could not run.');
    return data;
  }

  function showLocalResults(data) {
    id('atlas-full-ranking').hidden=false;
    id('atlas-full-ranking').open=true;
    id('atlas-result-layout').hidden=false;
    id('atlas-result-layout').classList.add('upload-comparison');
    const rankings = data.tables.selected_fingerprint_ranking;
    const scored = rankings.filter(row => row.score !== null).length;
    const warnings = [...(data.audit.input_warnings ?? [])];
    if (!scored) warnings.push('No targets met this fingerprint’s shared-feature and response requirements. Check annotations, choose a compatible reference dataset, or select a supported fingerprint.');
    id('query-issues').replaceChildren(...warnings.map(message => cell('li', message)));
    status.textContent = data.audit.reference_profiles + ' reference profiles · ' +
      scored + ' of ' + rankings.length + ' targets scored.';
    id('query-method-detail').textContent = selectedMethodLabel() + ' · '+scoreModeNames[activeScoreMode]+' · Across-study target ranking';
    renderTable(id('query-rankings'), ['Rank', 'Reference target', 'Cosine similarity', 'Scored profiles', 'Source studies'],
      rankings.map(row => [number(row.rank_positive, Number.isInteger(row.rank_positive) ? 0 : 1),
        row.score === null ? targetLabel(row.target) : action(targetLabel(row.target), () => readLocalFeatures(data.token, row.target)),
        row.score === null ? 'Unscored' : number(row.score), String(row.eligible_references), String(row.eligible_sources)]));
    link.hidden = !data.token;
    link.href = '/api/export/' + encodeURIComponent(data.token);
    link.textContent = 'Download complete results ↓';
    link.onclick = null;
  }

  async function run(chosen, focusResults = !chosen) {
    if (busy) return;
    const pendingEpoch = epoch;
    await localAtlasReady;
    if (busy || pendingEpoch !== epoch || (chosen && queryProfile()?.id !== chosen.id)) return;
    const upload = chosen ? null : getUpload();
    if (!chosen && !upload) return;
    if (!chosen) {
      activeScoreMode=similarityMode.value;
      quantitativeRows = {};
      currentComposition={};
    fullPercentageRows={};
      quantitativeMeta = {};
      originalNames = {query:{},reference:{}};
      displayMode.value = 'response';
    }
    busy = true;
    const request = ++epoch;
    output.hidden = false;
    summary.hidden = true;
    for(const name of ['profile-ranking-overview','lipid-reference-picker'])if(id(name))id(name).hidden=true;
    evidence.hidden = true;
    const issues = id('query-issues');
    status.textContent = chosen ? 'Loading precomputed results…' : 'Checking input…';
    id('query-method-detail').textContent = '';
    issues.replaceChildren();
    uploadButton.disabled = true;
    if (focusResults&&parent===window) output.scrollIntoView({block: 'start'});
    try {
      const local = localEngine;
      let result;
      if (chosen) {
        result = await readAtlasRanking(chosen, method.value);
      } else if (local) {
        const form = localForm(upload);
        const report = await postLocal('/api/validate-input', form);
        if (epoch !== request) return;
        if (report.issues.length && !acceptedWarnings) {
          status.textContent = 'Review excluded rows. Correct your CSV and upload again, or continue with the valid rows.';
          const warnings = report.issues.slice(0, 12).map(row =>
            'Row ' + row.input_row + ' · ' + row.original + ' · ' + row.reason);
          issues.replaceChildren(...warnings.map(message => cell('li', message)));
          if (report.issues.length > warnings.length) {
            issues.append(cell('li', (report.issues.length - warnings.length) + ' additional rows excluded.'));
          }
          acceptedWarnings = true;
          return;
        }
        if (report.parent_features < 15 && method.value === 'S1') {
          status.textContent = 'Cannot score lipid species with fewer than 15 usable input species. Check the CSV or select a supported fingerprint.';
          issues.replaceChildren(...report.warnings.map(message => cell('li', message)));
          return;
        }
        status.textContent = 'Calculating similarity…';
        result = await postLocal('/api/analyze', form);
      } else {
        if(!analysisConfiguration)throw new Error(configurationError||'The analysis configuration could not load. Please refresh.');
        const options={...upload.options,fingerprint:method.value,similarity_mode:similarityMode.value,...(isChain()?{chain_config:chainConfig()}:{})};
        if(analysisConfiguration.mode==='server'){
          result=await analyzeOnServer(analysisConfiguration,upload,options,atlasIdentity,message=>{if(epoch===request)status.textContent=message;});
        }else{
          status.textContent='Loading reference summaries and calculating similarity…';
          result=await compareAtlasUpload(csvResponses(upload),options,profiles,atlasIdentity);
        }
      }
      if (epoch !== request) return;
      if (chosen) showAtlasRanking(result, chosen);
      else if (local) showLocalResults(result);
      else showPublicResults(result);
      summary.hidden = false;
    } catch (error) {
      if (epoch === request) status.textContent = error.message;
    } finally {
      if (epoch === request) {
        busy = false;
        uploadButton.disabled = !getUpload();
        uploadButton.textContent = localEngine
          ? acceptedWarnings && summary.hidden ? 'Continue with valid rows' : 'Analyze CSV'
          : 'Analyze CSV';
      }
    }
  }

  study.addEventListener('change', () => {
    requestedStudy = study.value;
    updateProfiles();
  });
  id('explore-search').addEventListener('input', () => {
    requestedStudy = study.value;
    renderStudies();
  });
  profile.addEventListener('change', () => {
    updateReferenceOptions();
    refreshVisibleRanking();
  });
  similarityMode.addEventListener('change',()=>{
    displayMode.value='response';
    updateReferenceOptions();
    if(view==='explore')renderStudies();
    else clear();
  });
  for(const control of [chainLevel,chainGrouping])control.addEventListener('change',()=>{
    featureClass.value='';
    displayMode.value='response';
    if(view==='explore')renderStudies();else clear();
  });
  featureClass.addEventListener('change',renderFeatures);
  displayMode.addEventListener('change',renderFeatures);
  amountScale.querySelectorAll('button').forEach(button=>button.addEventListener('click',()=>{
    amountScaleValue=button.dataset.scale;
    amountScale.querySelectorAll('button').forEach(item=>item.setAttribute('aria-pressed',String(item===button)));
    renderFeatures();
  }));
  featureSort.addEventListener('change',renderFeatures);
  id('atlas-reference-filter').addEventListener('input',renderReferenceCards);
  reference.addEventListener('change', clear);
  method.addEventListener('change', () => {
    if (view === 'explore') {
      explorerMethod = method.value;
      renderStudies();
    } else {
      id('atlas-chain-controls').hidden = !isChain();
      uploadMethod = method.value;
      clear();
    }
  });
  for (const [index, tab] of fingerprintTabs.entries()) {
    tab.addEventListener('click', () => changeFingerprintTab(tab));
    tab.addEventListener('keydown', event => {
      const count = fingerprintTabs.length;
      const position = {ArrowRight: (index + 1) % count, ArrowLeft: (index + count - 1) % count, Home: 0, End: count - 1}[event.key];
      if (position === undefined) return;
      event.preventDefault();
      changeFingerprintTab(fingerprintTabs[position]);
      fingerprintTabs[position].focus({preventScroll:true});
    });
  }
  uploadButton.addEventListener('click', () => run());
  async function chooseStudy(source, runExample = false, profileSetting = null) {
    requestedStudy = source;
    id('explore-search').value = '';
    id('explore-filter').open = false;
    await localAtlasReady;
    const available = studyAvailability?.sources[source] ?? {};
    const preferred = profileSetting || (runExample ? 'S1|abundance' : availabilitySetting());
    const setting = available[preferred] > 0 ? preferred :
      ['S1|abundance','S2|abundance','C1|abundance','chain:sum-pooled-composition|abundance',...Object.keys(available)]
        .find(key => available[key] > 0);
    if (setting && setting !== availabilitySetting()) {
      const [feature, mode] = setting.split('|');
      if (feature.startsWith('chain:')) {
        const [level, scope, grouping] = feature.slice(6).split('-');
        chainLevel.value = level;
        chainGrouping.value = grouping;
        explorerMethod = scope === 'class' ? 'A1' : 'F1';
      } else explorerMethod = feature;
      activeFingerprintTab = fingerprintTabs.find(tab => tab.dataset.fingerprints.split(' ').includes(explorerMethod));
      for (const tab of fingerprintTabs) {
        tab.setAttribute('aria-selected', String(tab === activeFingerprintTab));
        tab.tabIndex = tab === activeFingerprintTab ? 0 : -1;
      }
      similarityMode.value = mode;
      displayMode.value = 'response';
      featureClass.value = '';
      updateFingerprintOptions();
    }
    if (studyAvailability && !setting) {
      id('explore-search').value = studies.find(item => item.sourceId === source)?.name ?? source;
      id('explore-filter').open = true;
    }
    await renderStudies();
    if (!runExample || view !== 'explore' || study.value !== source) return;
    const boneMarrow = profiles.find(item => item.source === publicStudy && item.context === 'Bone marrow')?.id ?? 'Bone marrow';
    if ([...profile.options].some(option => option.value === boneMarrow)) profile.value = boneMarrow;
    updateReferenceOptions();
    refreshVisibleRanking();
  }
  id('show-online-example').addEventListener('click', () => {
    chooseStudy(publicStudy);
    study.focus({preventScroll:true});
  });
  const localAtlasReady = connectAtlas().catch(error => {
    id('atlas-availability').textContent = error.message;
  });
  return {
    showInput, clear,
    async getSourceAvailability() {
      await localAtlasReady;
      return studyAvailability;
    },
    inputChanged() {
      clear();
      updateReferenceOptions();
    },
    setSources(sources) {
      studies = sources;
      renderStudies();
    },
    chooseStudy,
    async chooseProfile(profileId) {
      const selection = ++profileSelectionEpoch;
      await localAtlasReady;
      if (selection !== profileSelectionEpoch) return;
      const chosen = profiles.find(item => item.id === profileId);
      if (!chosen) throw new Error('Choose a profile in the current atlas.');
      if (!Object.values(studyAvailability?.profiles[profileId] || {}).some(value => value > 0)) {
        clear();
        throw new Error('This profile has no supported comparison in the available settings.');
      }
      const options=studyAvailability.profiles[profileId];const setting=options[availabilitySetting()]>0?availabilitySetting():['S1|abundance','S2|abundance','C1|abundance',...Object.keys(options)].find(key=>options[key]>0);
      await chooseStudy(chosen.source,false,setting);
      if (selection !== profileSelectionEpoch) return;
      if (study.value !== chosen.source || ![...profile.options].some(option => option.value === profileId)) {
        throw new Error('This profile has no supported comparison in the available settings.');
      }
      profile.value = profileId;
      updateReferenceOptions();
      refreshVisibleRanking();
    },
    searchStudies(term) {
      id('explore-search').value = term;
      id('explore-filter').open = Boolean(term.trim());
      renderStudies();
    }
  };
}
