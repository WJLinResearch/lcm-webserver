// Saved pair results only: one table and one detail view, without summary tabs.
import {escapeHTML as esc,csvDownload,describeConfiguration,classify,configurationOrder,sharedPanelHelp} from './fingerprint-summary.mjs';
import {renderPairDetail} from './summary-detail.mjs';
import {qcLabel} from './qc-display.mjs';
const finite=Number.isFinite,fmt=value=>finite(value)?value.toFixed(4):'—';
export function comparisonRows(entries,ids){
 const allowed=new Set(ids);
 return entries.filter(e=>allowed.has(e.configuration)&&classify(e,e.eligibility).status==='Scored')
  .sort((a,b)=>configurationOrder(a.configuration,b.configuration)||a.pair_key.localeCompare(b.pair_key));
}
export function renderPairComparisons(root,{entries,selectedConfigurations,metadata,loadDetail,loadNames}){
 let ids=[...selectedConfigurations],active=null,epoch=0;
 const names=new Map(metadata.map(m=>[m.id,m.profile_display||m.display_name||m.id]));
 const label=id=>names.get(id)||id;
 const pairLabel=e=>{const p=e.pair_data,a=label(p.left),b=label(p.right);return a===b?a+' · '+p.left.split('|').at(-1)+' ↔ '+p.right.split('|').at(-1):a+' ↔ '+b};
 const key=e=>e.pair_key+'::'+e.configuration;
 const help=(title,html)=>{document.getElementById('context-help-title').textContent=title;document.getElementById('context-help-body').innerHTML=html;document.getElementById('context-help').showModal()};
 root.classList.add('pair-comparison-workspace');
 root.innerHTML='<div class="summary-heading"><h2>Profile comparison results</h2><button class="tip" type="button" data-pair-help aria-label="About pairwise comparison results">?</button></div><p class="micro" data-pair-count></p><div class="summary-table pair-result-table" role="region" aria-label="All selected pair and fingerprint results" tabindex="0"><table><thead><tr><th>Profile pair</th><th>Fingerprint</th><th>Pairwise similarity</th><th>Shared features</th><th>Coverage</th><th>QC</th><th>Status</th></tr></thead><tbody data-pair-rows></tbody></table></div><button type="button" data-pair-csv>Download complete pair results CSV</button><div class="pair-view-controls"><label data-pair-selector>Profile pair<select data-view-pair></select></label><label data-config-selector>Viewing fingerprint<select data-view-fingerprint></select></label></div><div data-pair-detail></div>';
 const el=selector=>root.querySelector(selector);
 el('[data-pair-help]').onclick=()=>help('Pairwise comparisons','<p>Each row is one selected profile pair and fingerprint. Similarity and shared-feature values are the existing saved results. Coverage is shared features / eligible query features when this denominator is available. QC lists the two profiles in query / reference order.</p><p>Only scoreable comparisons are shown. Unavailable comparisons retain their original status in the complete CSV. Scores from different fingerprints are not an accuracy ranking.</p><p>'+esc(sharedPanelHelp)+'</p>');
 async function open(entry){
  if(!entry)return;
  active=entry;const request=++epoch;
  el('[data-view-pair]').value=entry.pair_key;
  const configs=[...new Set(comparisonRows(entries,ids).filter(e=>e.pair_key===entry.pair_key).map(e=>e.configuration))];
  el('[data-view-fingerprint]').innerHTML=configs.map(cid=>'<option value="'+esc(cid)+'">'+esc(describeConfiguration(cid).label)+'</option>').join('');
  el('[data-view-fingerprint]').value=entry.configuration;el('[data-config-selector]').hidden=configs.length<=1;
  root.querySelectorAll('[data-pair-row]').forEach(row=>row.classList.toggle('pair-row-active',row.dataset.pairRow===key(entry)));
  const target=el('[data-pair-detail]');target.textContent='Loading saved comparison…';
  try{
   const p=entry.pair_data,data=await loadDetail(p.left,p.right,entry.configuration);
   if(request!==epoch||!root.isConnected)return;
   renderPairDetail(target,{configuration:entry.configuration,pair:{...p,...data.pair,left:p.left,right:p.right,QC:p.QC},metadata,quantities:data,loadNames:()=>loadNames(p.left,p.right)});
  }catch(error){if(request===epoch)target.textContent=error.message}
 }
 function render(){
  const rows=comparisonRows(entries,ids),pairs=[...new Map(rows.map(e=>[e.pair_key,e])).values()];
  el('[data-pair-count]').textContent=pairs.length+' profile pairs · '+rows.length+' scoreable fingerprint comparisons';
  el('[data-pair-rows]').innerHTML=rows.map(e=>{const p=e.pair_data,q=e.eligibility?.query_features;
   return '<tr data-pair-row="'+esc(key(e))+'"><td>'+esc(pairLabel(e))+'</td><td><button class="summary-config" type="button" data-open-pair="'+esc(key(e))+'">'+esc(describeConfiguration(e.configuration).label)+'</button></td><td>'+fmt(p.score)+'</td><td>'+p.shared+'</td><td>'+esc(q?p.shared+' / '+q:p.shared)+'</td><td>'+esc((p.QC||[]).map(qcLabel).join(' / '))+'</td><td>Scored</td></tr>'}).join('');
  el('[data-view-pair]').innerHTML=pairs.map(e=>'<option value="'+esc(e.pair_key)+'">'+esc(pairLabel(e))+'</option>').join('');el('[data-pair-selector]').hidden=pairs.length<=1;
  root.querySelectorAll('[data-open-pair]').forEach(button=>button.onclick=()=>open(rows.find(e=>key(e)===button.dataset.openPair)));
  const selected=rows.find(e=>active&&key(e)===key(active))||rows.find(e=>active&&e.pair_key===active.pair_key)||rows.find(e=>e.configuration==='S1|abundance')||rows[0];
  if(!selected){++epoch;active=null;el('[data-pair-detail]').textContent='No selected pair has a score for these fingerprints.';el('.pair-view-controls').hidden=true;return}
  el('.pair-view-controls').hidden=false;open(selected);
 }
 el('[data-view-pair]').onchange=()=>{const rows=comparisonRows(entries,ids).filter(e=>e.pair_key===el('[data-view-pair]').value);open(rows.find(e=>e.configuration===active?.configuration)||rows[0])};
 el('[data-view-fingerprint]').onchange=()=>open(comparisonRows(entries,ids).find(e=>e.pair_key===active?.pair_key&&e.configuration===el('[data-view-fingerprint]').value));
 el('[data-pair-csv]').onclick=()=>csvDownload('LCM_Complete_Pair_Fingerprint_Results.csv',entries.map(e=>({query_id:e.pair_data.left,reference_id:e.pair_data.right,configuration:e.configuration,...e.pair_data,features:undefined,QC:(e.pair_data.QC||[]).join(' / '),eligibility_reason:e.eligibility?.reason||'',analysis_status:classify(e,e.eligibility).status})));
 render();
 return {setConfigurations(next){if(JSON.stringify(ids)===JSON.stringify(next))return;ids=[...next];render()},selectConfiguration(cid){const row=comparisonRows(entries,ids).find(e=>e.pair_key===active?.pair_key&&e.configuration===cid);if(row&&key(row)!==key(active))open(row)}};
}
