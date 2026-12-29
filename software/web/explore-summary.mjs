import {renderPairComparisons} from './pair-comparison-view.mjs';
import {renderFingerprintSummary,independentResults,describeConfiguration,csvDownload,escapeHTML as esc} from './fingerprint-summary.mjs';
import {qcLabel} from './qc-display.mjs';
import {renderPairDetail,renderStoredConfiguration} from './summary-detail.mjs';
import {renderResults,referenceQCCounts} from './results-view.mjs';
import {integratedView} from './integration-view.mjs';
while(!window.LCMUsabilityReady)await new Promise(r=>setTimeout(r,50));
const U=window.LCMUI,M=U.metadata,A=U.atlas,D=window.LCMReferenceData,$=id=>document.getElementById(id),lookup=new Map(M.map(m=>[m.id,m]));
const profileLabel=id=>{const m=lookup.get(id);return m?.profile_display||m?.display_name||id},qc=(id,cid)=>D.configurations[cid]?.profiles[id]?.[0]||'unknown',warning=id=>!!D.coverage_warning_profiles[id];
const pairCache=new Map(),detailCache=new Map(),namesCache=new Map(),rankCache=new Map(),compatCache=new Map();
const cached=async(map,key,fn)=>{if(!map.has(key))map.set(key,fn().catch(e=>{map.delete(key);throw e}));return map.get(key)};
const names=id=>cached(namesCache,id,()=>U.api('/api/legacy/names?id='+encodeURIComponent(id)));
const detail=(q,r,c)=>cached(detailCache,[q,r,c].join('|'),()=>U.api('/api/legacy/detail?'+new URLSearchParams({query:q,reference:r,configuration:c})));
const compatibility=(id,tier='atlas')=>cached(compatCache,id+'|'+tier,()=>U.api('/api/atlas-compatibility',{profile_id:id,options:{reference_mode:tier}}));
function enrichedMetadata(){return M.map(m=>({...m,coverage_warning:warning(m.id)}))}
function nativeEntry(pid,cid,data,options={}){return {configuration:cid,species:lookup.get(pid).species,direction:lookup.get(pid).direction,reference_mode:options.reference_mode||'atlas',query_profile_id:pid,query_label:profileLabel(pid),options:{...options,atlas_query_id:pid,configuration:cid},data}}
function nativeData(pid,cid,rows){let n=0;return {version:A.version,configuration:cid,reference_mode:'atlas',query_profile_id:pid,reference_profiles:rows.length,rows:rows.map(r=>({...r,profile:profileLabel(r.reference_id),rank:r.score===null?null:++n})),QC:{status:qc(pid,cid)},coverage_diagnostics:{group_membership_unequal:warning(pid)}}}
async function showDetail(entry,root,selected){
 if(entry.data.compact_integrated_result){renderStoredConfiguration(root,entry);return}
 if(!entry.data.rows){U.resultView(entry.data,{options:entry.options,explain:entry.explain},root);return}
 const rows=entry.data.rows,chosen=rows.some(r=>r.reference_id===selected&&typeof r.score==='number')?selected:rows.find(r=>typeof r.score==='number')?.reference_id;
 if(!chosen){root.textContent='No scoreable comparison for this configuration.';return}
 root.innerHTML='<div data-profile-ranking></div><div data-profile-pair></div>';
 const openPair=async rid=>{const target=root.querySelector('[data-profile-pair]');target.textContent='Loading saved profile details…';try{const d=await detail(entry.query_profile_id,rid,entry.configuration);renderPairDetail(target,{configuration:entry.configuration,pair:{...d.pair,left:entry.query_profile_id,right:rid,QC:[qc(entry.query_profile_id,entry.configuration),qc(rid,entry.configuration)]},quantities:d,metadata:enrichedMetadata(),loadNames:()=>Promise.all([names(entry.query_profile_id),names(rid)])});if(entry.resultTab==='sources'){
 target.querySelector('[data-pair-tab=names]')?.click();const panel=target.querySelector('[data-pair-panel=names]'),evidence=document.createElement('section');evidence.innerHTML='<h3>All reference profiles · sources & QC</h3><div class="summary-table"><table><thead><tr><th>Reference profile</th><th>Source</th><th>Reference QC</th><th>Similarity</th><th>Shared features</th><th>Status</th></tr></thead><tbody>'+rows.map(r=>'<tr><td>'+esc(profileLabel(r.reference_id))+'</td><td>'+esc(window.LCMDisplay.source(lookup.get(r.reference_id)?.source_family))+'</td><td>'+esc(qcLabel(r.reference_QC))+'</td><td>'+(typeof r.score==='number'?r.score.toFixed(4):'—')+'</td><td>'+r.shared_features+'</td><td>'+esc(String(r.status).replaceAll('_',' '))+'</td></tr>').join('')+'</tbody></table></div><button type="button" data-source-export>Download reference evidence CSV</button>';panel.append(evidence);evidence.querySelector('[data-source-export]').onclick=()=>csvDownload('LCM_Reference_Sources_QC.csv',rows.map(r=>({query_id:entry.query_profile_id,configuration:entry.configuration,...r})))
 }}catch(e){target.textContent=e.message}};
 renderResults(root.querySelector('[data-profile-ranking]'),{kind:'profile',deferDetails:entry.resultTab==='ranking',configuration:entry.configuration,referenceQC:referenceQCCounts(rows),description:profileLabel(entry.query_profile_id)+' · '+describeConfiguration(entry.configuration).label,definition:'Atlas480 profile comparison. Species, perturbation direction and quantification must agree. Same-study comparisons remain included.',metrics:[[rows.filter(r=>r.score!==null).length,'Scored references'],[rows.length,'Atlas candidates (all QC states)'],[qc(entry.query_profile_id,entry.configuration),'Query QC']],rows:rows.map(r=>({id:r.reference_id,label:profileLabel(r.reference_id),rank:r.rank,score:r.score,support:r.shared_features,source:window.LCMDisplay.source(lookup.get(r.reference_id)?.source_family),status:r.status})),exportRows:rows,evidence:rows.map(r=>({reference_id:r.reference_id,score:r.score,support:r.reference_QC})),selected:chosen,select:async(rid,event)=>{if(event?.open&&entry.onNavigate){entry.onNavigate('comparison',rid);return {title:profileLabel(rid),features:[],contributions:[]}}await openPair(rid);return {title:profileLabel(rid),features:[],contributions:[]}}});
 // The pair renderer retains plots, values, annotations and exports in one shared view.
 const ranking=root.querySelector('[data-profile-ranking]');ranking.querySelector('.rv-tabs')?.remove();ranking.querySelectorAll('[data-section]').forEach(s=>{if(s.dataset.section!=='ranking')s.hidden=true});
 ranking.hidden=['comparison','sources'].includes(entry.resultTab);root.querySelector('[data-profile-pair]').hidden=!ranking.hidden;
}
// Selected-profile comparisons: retain each pair and each configuration independently.
// One upper scope; a viewing selector appears only for multiple chosen results.
const selectedFingerprint=document.createElement('p');selectedFingerprint.id='selected-fingerprint-label';selectedFingerprint.className='micro';$('selected-profile-summary').after(selectedFingerprint);$('explore-configuration').closest('label').hidden=true;
const viewingLabel=document.createElement('label');viewingLabel.className='comparison-viewing-fingerprint';viewingLabel.textContent='Viewing fingerprint';const viewingSelect=document.createElement('select');viewingSelect.id='comparison-viewing-fingerprint';viewingLabel.append(viewingSelect);$('selected-comparison-panel').querySelector('[data-selection-panel=heatmap]').prepend(viewingLabel,selectedFingerprint);
const chosenConfigurations=()=>window.LCMBrowseFingerprintScope?.ids||[$('filter-configurations').value||'S1|abundance'];
let activeComparisonConfiguration=null,previousScope='';
function displayComparison(cid){
 if(activeComparisonConfiguration===cid)return;activeComparisonConfiguration=cid;
 selectedFingerprint.textContent=cid?'Fingerprint: '+describeConfiguration(cid).label:'Choose at least one fingerprint above.';
 window.LCMComparisonSummary?.setConfigurations?.(chosenConfigurations());window.LCMComparisonSummary?.selectConfiguration?.(cid);
 if(!cid)$('heatmap-output').replaceChildren();
 if(cid&&$('explore-configuration').value!==cid){$('explore-configuration').value=cid;$('explore-configuration').dispatchEvent(new Event('change'))}
}
function syncComparisonConfiguration(){
 const ids=chosenConfigurations(),key=JSON.stringify(ids);if(key===previousScope)return;previousScope=key;
 viewingSelect.replaceChildren(...ids.map(cid=>{const o=document.createElement('option');o.value=cid;o.textContent=describeConfiguration(cid).label;return o}));viewingLabel.hidden=ids.length<=1;selectedFingerprint.hidden=ids.length>1;
 const cid=ids.includes(activeComparisonConfiguration)?activeComparisonConfiguration:ids.includes('S1|abundance')?'S1|abundance':ids[0];viewingSelect.value=cid||'';displayComparison(cid);
}
viewingSelect.onchange=()=>displayComparison(viewingSelect.value);
window.addEventListener('LCM:browse-fingerprint-scope',syncComparisonConfiguration);window.addEventListener('LCM:browse-filters',syncComparisonConfiguration);syncComparisonConfiguration();
const comparisonConfiguration=()=>activeComparisonConfiguration||chosenConfigurations()[0];
let comparisonBusy=false;
U.compareSelected=async()=>{
 if(comparisonBusy)return null;comparisonBusy=true;const ids=[...(window.LCMSelectedIDs||[])],out=$('comparison'),selectedScope=out.querySelector('[data-context]')?.value;out.hidden=false;
 try{
  if(ids.length<2||ids.length>6)throw Error('Choose 2–6 profiles for pair comparisons.');
  out.textContent='Loading saved profile comparisons…';const saved=await cached(pairCache,JSON.stringify(ids)+'|all',()=>U.api('/api/cached-profile-comparisons',{ids}));const plans=await Promise.all(ids.map(id=>saved.eligibility?.[id]?{configurations:saved.eligibility[id]}:compatibility(id))),selected=A.configurations.map(c=>c.id),entries=[],eligible=[];let reused=0,executed=0;
  if(JSON.stringify(ids)!==JSON.stringify(window.LCMSelectedIDs||[]))return null;
  const savedResults=new Map(saved.results.map(r=>[r.configuration,r]));
  for(const cid of selected){
   const allowed=ids.some((id,i)=>plans[i].configurations.find(c=>c.configuration===cid)?.compatible);if(!allowed)continue;
   const d=savedResults.get(cid);if(!d)continue;
   for(const p of d.pairs){const l=lookup.get(p.left),r=lookup.get(p.right),pairkey=p.left+' / '+p.right;
    const req=plans[ids.indexOf(p.left)].configurations.find(c=>c.configuration===cid);
    entries.push({configuration:cid,query_profile_id:p.left,pair_key:pairkey,pair_label:profileLabel(p.left)+' ↔ '+profileLabel(p.right),species:l.species,direction:l.direction,reference_mode:'specified_profiles',pair_data:p,data:{QC:{status:p.QC?.join(' / ')||'unknown'},coverage_diagnostics:{group_membership_unequal:warning(p.left)||warning(p.right)}},allPairs:d.pairs,eligibility:req});
   }
  }
  for(let i=0;i<ids.length;i++)for(let j=i+1;j<ids.length;j++)for(const c of A.configurations){const a=plans[i].configurations.find(x=>x.configuration===c.id),b=plans[j].configurations.find(x=>x.configuration===c.id),m=lookup.get(ids[i]),r=lookup.get(ids[j]),ok=a.compatible&&b.compatible&&['species','direction','quantification'].every(k=>m[k]===r[k]);eligible.push({...a,compatible:ok,reason:ok?'':a.reason||b.reason||'Biological context or quantification differs',scope:[ids[i],m.species,m.direction,'specified_profiles',ids[i]+' / '+ids[j]].join('|')})}
  const controller=renderPairComparisons(out,{entries,selectedConfigurations:chosenConfigurations(),metadata:enrichedMetadata(),loadDetail:detail,loadNames:(left,right)=>Promise.all([names(left),names(right)])});
  window.LCMComparisonSummary=controller;
  $('selected-comparison-panel').hidden=false;return {entries,computed:executed,reused};
 }catch(error){if(JSON.stringify(ids)===JSON.stringify(window.LCMSelectedIDs||[]))out.textContent=error.message;return null}finally{comparisonBusy=false}
};
window.LCMComparisonReady=true;
// Native Atlas queries use the existing private resumable job service.
const panel=$('fingerprint-summary-panel'),box=document.createElement('section');box.className='explore-summary-controls';box.innerHTML=`<h3>Fingerprint results</h3><div class="filter-grid"><label>Query profile<select id="summary-atlas-query">${M.map(m=>`<option value="${esc(m.id)}">${esc(profileLabel(m.id))}</option>`).join('')}</select></label><label>Analysis mode<select id="summary-atlas-mode"><option value="manual">Manual</option><option value="all">All-compatible</option><option value="integrated">Integrated — exploratory</option><option value="automatic">Automatic — exploratory</option></select></label><label>Reference scope<select id="summary-atlas-tier"><option value="atlas">Atlas480 — profile comparisons</option><option value="formal">Standard — gene ranking</option><option value="strict">Strict — gene ranking</option><option value="exploratory">Exploratory — gene ranking</option></select></label><label>Fingerprint configuration<select id="summary-atlas-config">${['Species','Molecular species','Class','Chain'].map(f=>`<optgroup label="${f}">${A.configurations.filter(c=>describeConfiguration(c.id).family===f).map(c=>`<option value="${esc(c.id)}">${esc(describeConfiguration(c.id).label)}</option>`).join('')}</optgroup>`).join('')}</select></label></div><details id="summary-atlas-integration" hidden><summary>Integrated configuration selection and weights</summary><label>Configuration IDs (optional, comma separated)<input id="summary-atlas-configs" placeholder="All eligible integration configurations"/></label><label>Family weights JSON (optional)<input id="summary-atlas-weights" placeholder='{"Species":25,"Molecular":25,"Class":25,"Chain":25}'/></label></details><p class="micro" id="summary-atlas-scope">Atlas480 retains all 479 other profiles, including same-study comparisons. Incompatible contexts remain unscored.</p><button type="button" class="button solid" id="summary-atlas-run">Run selected fingerprints</button><button type="button" id="summary-atlas-pause" hidden>Pause after current configuration</button><p id="summary-atlas-progress" role="status"></p><p id="summary-atlas-private"></p><section id="summary-atlas-results" hidden></section>`;
const frame=$('ranking-frame');panel.append(box);const legacy=document.createElement('details');
let atlasBusy=false,pause=false,job=null,completed=0,analyses=[],requirements=[],reusedAnalyses=[];
const rankKey=(pid,cid,tier)=>[pid,cid,tier].join('|');
function routeQuery(){const id=new URLSearchParams(location.hash.split('?')[1]||'').get('profile');if(lookup.has(id)&&!atlasBusy&&!window.LCMExploreRanking)$('summary-atlas-query').value=id}routeQuery();window.addEventListener('hashchange',routeQuery);
$('summary-atlas-mode').onchange=()=>{const mode=$('summary-atlas-mode').value,multi=['integrated','automatic'].includes(mode);$('summary-atlas-config').closest('label').hidden=mode!=='manual';$('summary-atlas-integration').hidden=mode!=='integrated';$('summary-atlas-scope').textContent=multi?'Integrated and Automatic require Standard gene references; choose that scope explicitly.':'Atlas480 retains all 479 other profiles. Formal gene ranking keeps the existing source-family exclusion.'};
window.addEventListener('message',event=>{if(event.origin!==location.origin||event.source!==frame.contentWindow||event.data?.type!=='LCM-atlas-ranking-result')return;const {query_id:pid,configuration:cid,rows}=event.data;window.LCMLastRankingProfile=pid;if(!lookup.has(pid)||!A.configurations.some(c=>c.id===cid))return;rankCache.set(rankKey(pid,cid,'atlas'),nativeEntry(pid,cid,nativeData(pid,cid,rows)));if(!atlasBusy&&!window.LCMCurrentQueryProfile)$('summary-atlas-query').value=pid});
function renderAtlas(){const x=independentResults(analyses);x.entries.forEach(e=>{e.query_label=profileLabel(e.query_profile_id);if(e.data)rankCache.set(rankKey(e.query_profile_id,e.configuration,e.reference_mode),{...e,options:{...e.options,configuration:e.configuration,analysis_mode:'manual'}})});const out=$('summary-atlas-results');out.hidden=false;if(x.entries.length)legacy.open=false;window.LCMAtlasSummary=renderFingerprintSummary(out,{registry:A.configurations,entries:x.entries,integrations:x.integrations,eligibility:requirements,title:'Fingerprint Summary',onOpen:(e,root,id)=>showDetail(e,root,id),onIntegrated:(e,root)=>integratedView(root,e.data,{save:U.download,tableCSV:U.csv,scroll:false})})}
async function requestJob(path,method='GET',body=null,extra={}){
 const requestID=crypto.randomUUID().replaceAll('-','');
 for(let tries=0;;tries++){const r=await fetch(path,{method,headers:{...(job?{Authorization:'Bearer '+job.token}:{}),'Content-Type':'application/json',...extra},...(body?{body:JSON.stringify({...body,...(path.endsWith('/advance')?{request_id:requestID}:{})})}:{})});const d=await r.json();if([409,429,503].includes(r.status)&&tries<12){$('summary-atlas-progress').textContent='Service busy; completed results are retained.';await new Promise(resolve=>setTimeout(resolve,Math.max(1,Number(r.headers.get('Retry-After'))||2)*1000));continue}if(!r.ok)throw Error(d.error||'Job request failed');return d}
}
function jobLink(){const line=$('summary-atlas-private');line.replaceChildren();const a=document.createElement('a');a.href='#explore?view=browse&mode=ranking&profile='+encodeURIComponent($('summary-atlas-query').value)+'&atlasjob='+job.id+'.'+job.token;a.textContent='Private result bookmark';const del=document.createElement('button');del.type='button';del.textContent='Delete server job';del.onclick=async()=>{pause=true;await requestJob('/api/jobs/'+job.id,'DELETE');job=null;line.textContent='Server job deleted.'};line.append(a,document.createTextNode(' · Expires after 24 hours · '),del)}
async function continueAtlas(){let state=await requestJob('/api/jobs/'+job.id);for(;;){completed=state.completed;analyses=[...reusedAnalyses,...state.analyses];renderAtlas();$('summary-atlas-progress').textContent=`${state.completed}/${state.tasks.length} completed · ${reusedAnalyses.length} reused`;if(state.status==='completed'||state.status==='blocked_capacity'||pause)break;state=await requestJob('/api/jobs/'+job.id+'/advance','POST',{expected_index:completed})}}
$('summary-atlas-pause').onclick=()=>{pause=true};
$('summary-atlas-run').onclick=async()=>{
 if(atlasBusy)return;atlasBusy=true;pause=false;$('summary-atlas-run').disabled=true;$('summary-atlas-pause').hidden=false;
 try{const pid=$('summary-atlas-query').value,tier=$('summary-atlas-tier').value,mode=$('summary-atlas-mode').value,multi=['integrated','automatic'].includes(mode);if(multi&&tier!=='formal')throw Error('Select Standard gene ranking for Integrated or Automatic.');
  $('summary-atlas-progress').textContent='Checking saved Atlas profile eligibility…';requirements=(await compatibility(pid,tier)).configurations;
  const cfgs=multi?[mode==='automatic'?'Automatic':'Integrated']:mode==='all'?requirements.filter(c=>c.compatible).map(c=>c.configuration):[$('summary-atlas-config').value];
  const base={atlas_query_id:pid,reference_mode:tier,analysis_mode:multi?mode:'manual',input_mode:'log2FC',species:lookup.get(pid).species,direction:lookup.get(pid).direction};
  if(mode==='integrated'){const ids=$('summary-atlas-configs').value.trim();if(ids)base.configurations=ids.split(',').map(c=>c.trim());const weights=$('summary-atlas-weights').value.trim();if(weights)base.family_weights=JSON.parse(weights)}
  reusedAnalyses=multi?[]:cfgs.map(c=>rankCache.get(rankKey(pid,c,tier))).filter(Boolean);const tasks=cfgs.filter(c=>multi||!rankCache.has(rankKey(pid,c,tier))).map(configuration=>({...base,configuration}));analyses=[...reusedAnalyses];renderAtlas();
  if(!tasks.length){$('summary-atlas-progress').textContent=`${reusedAnalyses.length} configurations reused; no duplicate analysis.`;return}
  const token=Array.from(crypto.getRandomValues(new Uint8Array(32)),x=>x.toString(16).padStart(2,'0')).join('');job=null;const d=await requestJob('/api/jobs','POST',{csv:'Atlas profile: '+pid,tasks},{Authorization:'Bearer '+token,'Idempotency-Key':crypto.randomUUID().replaceAll('-','')});job={id:d.id,token:d.token};jobLink();await continueAtlas();
 }catch(e){$('summary-atlas-progress').textContent=e.message}finally{atlasBusy=false;$('summary-atlas-run').disabled=false;$('summary-atlas-pause').hidden=true}
};
async function restoreAtlas(){const match=location.hash.match(/[?&]atlasjob=([a-f0-9]{32})\.([A-Za-z0-9_-]+)/);if(!match||atlasBusy)return;atlasBusy=true;pause=false;job={id:match[1],token:match[2]};reusedAnalyses=[];jobLink();try{await continueAtlas()}catch(e){$('summary-atlas-progress').textContent=e.message}finally{atlasBusy=false}}
window.addEventListener('hashchange',restoreAtlas);restoreAtlas();

window.LCMExploreDetail=showDetail;
// The unified Explore workspace consumes the same saved Atlas ranking cache.
// No parser, QC, gene aggregation or alternative ranking is introduced here.
const nativePending=new Map(),snapshotPending=new Map();
const prefill=pid=>cached(snapshotPending,pid,async()=>{
 const snapshot=await U.api('/api/legacy/cached-rankings?'+new URLSearchParams({query:pid}));
 if(snapshot.version.atlas_sha256!==A.version.atlas_sha256)throw Error('Catalog version changed; reload this page.');
 const entries=Object.entries(snapshot.results).map(([cid,data])=>{const e=nativeEntry(pid,cid,nativeData(pid,cid,data.rows));rankCache.set(rankKey(pid,cid,'atlas'),e);return e});entries.configurations=snapshot.configurations;return entries;
});
window.LCMAtlasResults={compatibility,prefill,detail,names,load:async(pid,cid)=>{
 const key=rankKey(pid,cid,'atlas');if(rankCache.has(key))return rankCache.get(key);
 await prefill(pid);if(rankCache.has(key))return rankCache.get(key);
 return cached(nativePending,key,async()=>{const d=await U.api('/api/legacy/ranking?'+new URLSearchParams({query:pid,configuration:cid}));const e=nativeEntry(pid,cid,nativeData(pid,cid,d.rows));rankCache.set(key,e);return e});
}};
