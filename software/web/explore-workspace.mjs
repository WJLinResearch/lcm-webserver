import {searchableStudy} from './query-selector.mjs';
import {escapeHTML as esc,describeConfiguration,independentResults,classify} from './fingerprint-summary.mjs';

// One query, one reference scope, one results workspace. Atlas profiles keep
// their original compatibility/same-study rules and original profile ranks.
export function installExploreWorkspace({U,render,request,createUnified,run,privateLink,organismOptions}){
 const $=id=>document.getElementById(id),M=U.metadata,A=U.atlas,cache=window.LCMAtlasResults;
 const intro=$('fingerprint-summary-panel').querySelector(':scope > .micro');if(intro)intro.textContent='Inspect each fingerprint, or compare recurring top profiles across fingerprints.';
 const controls=$('summary-atlas-run').closest('.explore-summary-controls'),root=$('summary-atlas-results'),frame=$('ranking-frame');
 // Similarity Ranking remains in its own original three-tab workspace.
 const query=$('summary-atlas-query'),scope=$('summary-atlas-tier'),config=$('summary-atlas-config');
 const families=[...new Set(M.map(m=>m.source_family))].sort((a,b)=>window.LCMDisplay.source(a).localeCompare(window.LCMDisplay.source(b)));
 controls.querySelector('h3').remove();
 query.closest('label').insertAdjacentHTML('beforebegin',`<label>Query study<select id="ranking-study"><option value="">All studies</option>${families.map(f=>`<option value="${esc(f)}">${esc(window.LCMDisplay.source(f))}</option>`).join('')}</select></label>`);
 query.closest('label').after(config.closest('label'));config.closest('label').hidden=false;
 config.closest('label').firstChild.textContent='Selected fingerprint';
 scope.value='atlas';scope.closest('label').firstChild.textContent='Reference scope';
 const advanced=document.createElement('details');advanced.className='ranking-settings';advanced.innerHTML='<summary>Find a study</summary><div class="filter-grid" data-reference-settings></div>';
 controls.querySelector('.filter-grid').after(advanced);advanced.querySelector('div').append($('ranking-study').closest('label'),scope.closest('label'),config.closest('label'));
 advanced.querySelector('div').insertAdjacentHTML('beforeend',`<label>Reference organisms<select id="unified-atlas-organisms">${organismOptions()}</select></label><label>Reference direction<select id="unified-atlas-directions"><option value="both">Both directions</option><option value="LOF">LOF</option><option value="GOF">GOF</option></select></label><label><input id="unified-atlas-integrated" type="checkbox"> Include integrated ranking (exploratory)</label>`);
 config.closest('label').insertAdjacentHTML('afterend','<label>Fingerprint scope<select id="unified-atlas-scope"><option value="all">All eligible fingerprints</option><option value="single">Single fingerprint</option></select></label>');
 for(const id of ['summary-atlas-mode','summary-atlas-configs','summary-atlas-weights'])$(id)?.closest('label')?.setAttribute('hidden','');
 $('summary-atlas-integration').hidden=true;
 $('summary-atlas-scope').textContent='';$('summary-atlas-scope').hidden=true;
 const note=document.createElement('div');note.id='ranking-query-context';controls.querySelector('.filter-grid').after(note);
 // Progress and results are outside the settings form and remain visible.
 controls.after($('summary-atlas-progress'),$('summary-atlas-private'),root);
 $('summary-atlas-run').hidden=true;$('summary-atlas-run').textContent='Apply reference settings';advanced.append($('summary-atlas-run'));
 $('summary-atlas-pause').hidden=true;
 for(const id of ['summary-atlas-tier','summary-atlas-config','unified-atlas-scope'])$(id).closest('label').hidden=true;
 controls.querySelector('.filter-grid').prepend($('ranking-study').closest('label'));advanced.hidden=true;scope.value='atlas';$('unified-atlas-scope').value='all';
 const plans=new Map(),loaded=new Map(),failures=new Map(),batchJobs=new Map();let epoch=0,paused=false,current=null,started='',formalBusy=false;
 const entries=pid=>{if(!loaded.has(pid))loaded.set(pid,new Map());return loaded.get(pid)};
 const metadata=()=>M.find(m=>m.id===query.value);const onRanking=()=>document.querySelector('[data-browse-tab=ranking]')?.getAttribute('aria-selected')==='true';
 function fillProfiles(pid){const m=M.find(m=>m.id===pid)||metadata()||M[0];window.LCMCurrentQueryProfile=m.id;if($('ranking-study').value&&$('ranking-study').value!==m.source_family)$('ranking-study').value='';query.innerHTML=families.filter(f=>!$('ranking-study').value||f===$('ranking-study').value).map(f=>`<optgroup label="${esc(window.LCMDisplay.source(f))}">${M.filter(x=>x.source_family===f).map(x=>`<option value="${esc(x.id)}">${esc(x.profile_display||x.display_name)}</option>`).join('')}</optgroup>`).join('');query.value=m.id;
  $('unified-atlas-organisms').value=m.species;$('unified-atlas-directions').value=['LOF','GOF'].includes(m.direction)?m.direction:'both';
  const src=window.LCMDisplay.sources[m.source_family]||{},coverage=!!window.LCMReferenceData.coverage_warning_profiles[m.id];
  note.innerHTML=`<p>${esc([window.LCMDisplay.species(m.species),m.context_display,m.perturbation_display].filter(Boolean).join(' · '))}</p><p class="micro">QC: ${esc(({passed:'passed',failed:'QC not met',unknown:'unknown'}[m.QC_status]||m.QC_status))}${coverage?' · Coverage varies':''}</p><details class="query-details"><summary>Details</summary>${coverage?'<p>Observed lipid membership differs between groups; Amount and percentage changes may reflect coverage differences.</p>':''}<dl><dt>Study</dt><dd>${esc(window.LCMDisplay.source(m.source_family))}</dd><dt>Article</dt><dd>${esc(src.title||'Not reported')}</dd><dt>Profile</dt><dd>${esc(m.id)}</dd><dt>Source family</dt><dd>${esc(m.source_family)}</dd><dt>Measurement scale</dt><dd>${esc(m.quantification)}</dd><dt>QC</dt><dd>${esc(m.QC_reason||'See the recorded QC evidence.')}</dd></dl><p>${(src.urls||[]).filter(u=>/^https?:/.test(u)).map((u,i)=>`<a href="${esc(u)}" target="_blank" rel="noopener">Original source${(src.urls||[]).length>1?' '+(i+1):''} ↗</a>`).join(' · ')}</p></details>`;
  studySearch?.sync();
 }
 function settings(){const atlas=scope.value==='atlas';for(const id of ['unified-atlas-organisms','unified-atlas-directions','unified-atlas-integrated'])$(id).closest('label').hidden=atlas;$('summary-atlas-run').hidden=atlas;$('unified-atlas-integrated').disabled=scope.value!=='formal'||$('unified-atlas-scope').value==='single';if($('unified-atlas-integrated').disabled)$('unified-atlas-integrated').checked=false}
 function state(pid){const m=M.find(x=>x.id===pid),p=plans.get(pid),list=entries(pid),selected=$('unified-atlas-scope').value==='single'?[config.value]:p.configurations.filter(c=>c.compatible).map(c=>c.configuration);
  return {id:'atlas:'+pid,status:selected.every(c=>list.has(c)||failures.has(pid+'|'+c))?'completed':'running',analyses:[...list.values()].filter(e=>selected.includes(e.configuration)),plan:{query_profile_id:pid,native_atlas:true,query_features:m.features,input_records:0,parsed_records:0,configurations:p.configurations,contexts:[{species:m.species,direction:m.direction}],planned_combinations:selected.length,states:A.configurations.map(c=>{const a=p.configurations.find(x=>x.configuration===c.id);return {configuration:c.id,species:m.species,direction:m.direction,reference_mode:'atlas',reference_profiles:M.length-1,status:failures.has(pid+'|'+c.id)?'Failed':!a?.compatible?'Ineligible':!selected.includes(c.id)?'Not selected':list.has(c.id)?'Scored':'Pending',reason:failures.get(pid+'|'+c.id)||a?.reason||''}})}};
 }
 function paint(pid){if(current!==pid||scope.value!=='atlas'||!plans.has(pid))return;render(root,state(pid),(e,target,id)=>window.LCMExploreDetail(e,target,id))}
 async function loadOne(pid,cid){const list=entries(pid);if(list.has(cid))return true;try{const e=await cache.load(pid,cid);list.set(cid,e);failures.delete(pid+'|'+cid);return false}catch(error){failures.set(pid+'|'+cid,error.message);return false}}
 function progress(pid){
  const p=plans.get(pid);if(!p)return;
  const states=p.configurations.map(c=>classify(entries(pid).get(c.configuration)||{execution_status:failures.has(pid+'|'+c.configuration)?'Failed':c.compatible?'Pending':'Ineligible',reason:failures.get(pid+'|'+c.configuration)||c.reason},c));
  const processed=states.filter(s=>s.status!=='Pending').length,scored=states.filter(s=>s.status==='Scored').length,unscorable=states.filter(s=>s.status==='Unscorable').length,ineligible=states.filter(s=>s.status==='Ineligible').length,failed=states.filter(s=>s.status==='Failed').length;
  if(current===pid)$('summary-atlas-progress').textContent=processed===A.configurations.length?`Fingerprint analysis completed — ${processed}/${A.configurations.length} processed · ${scored} scored · ${unscorable} unscorable${ineligible?' · '+ineligible+' ineligible':''}${failed?' · '+failed+' failed':''}`:`Loading fingerprint results — ${processed}/${A.configurations.length} processed`;
 }
 function accept(pid,analyses){for(const a of analyses||[])if(a.error)for(const cid of a.options?.configurations||[])failures.set(pid+'|'+cid,a.error);for(const e of independentResults(analyses).entries){if(e.error)failures.set(pid+'|'+e.configuration,e.error);else if(e.data){entries(pid).set(e.configuration,e);failures.delete(pid+'|'+e.configuration)}}}
 async function native(pid){
  const key=pid+'|all';if(started===key)return;started=key;const generation=++epoch;current=pid;paused=false;$('summary-atlas-private').replaceChildren();$('summary-atlas-progress').textContent='Loading fingerprint results — 0/58 processed';
  try{
   if(!plans.has(pid)||plans.get(pid).loading){plans.set(pid,{loading:true,configurations:A.configurations.map(c=>({configuration:c.id,compatible:true,reason:''}))});paint(pid);const saved=await cache.prefill(pid),plan=saved.configurations?{configurations:saved.configurations}:await cache.compatibility(pid);plans.set(pid,plan);for(const entry of saved)entries(pid).set(entry.configuration,entry)}
   if(generation!==epoch)return;
   for(const option of config.options){const c=plans.get(pid).configurations.find(c=>c.configuration===option.value);option.disabled=c?.compatible===false;option.title=c?.reason||''}
   paint(pid);progress(pid);
   const missing=plans.get(pid).configurations.filter(c=>c.compatible&&!entries(pid).has(c.configuration)&&!failures.has(pid+'|'+c.configuration));
   if(!missing.length)return;
   let job=batchJobs.get(pid);
   if(!job||job.expires*1000<Date.now()){
    const token=Array.from(crypto.getRandomValues(new Uint8Array(32)),x=>x.toString(16).padStart(2,'0')).join('');
    job=await request('/api/atlas-fingerprint-jobs',{profile_id:pid,available:[...entries(pid).keys()]},null,'POST',{Authorization:'Bearer '+token,'Idempotency-Key':crypto.randomUUID().replaceAll('-','')});
    if(!job.id)return;batchJobs.set(pid,job);
   }
   let state=await request('/api/jobs/'+job.id,null,job);
   for(;;){
    accept(pid,state.analyses);if(generation!==epoch)return;paint(pid);progress(pid);
    if(state.status==='completed')break;
    if(state.status==='blocked_capacity')throw Error('Result storage limit reached. Completed results remain available.');
    state=await request('/api/jobs/'+job.id+'/advance',{expected_index:state.completed},job);
   }
  }catch(error){if(generation===epoch){started='';$('summary-atlas-progress').textContent=error.message+' Completed results remain available.'}}
 }
 root.requestConfiguration=cid=>{config.value=cid;paint(query.value)};
 function select(pid){const requested=M.find(m=>m.id===pid);if(requested){if(window.LCMCurrentQueryProfile!==pid)started='';fillProfiles(pid)}window.LCMCurrentQueryProfile=query.value;if(onRanking()){U.ensureRanking(query.value);return}if(scope.value==='atlas')return native(query.value);root.hidden=true;$('summary-atlas-progress').textContent='Query changed. Apply customized reference settings to load this scope.'}
 $('ranking-study').onchange=()=>{const m=M.find(x=>!$('ranking-study').value||x.source_family===$('ranking-study').value);fillProfiles(m.id);started='';select(m.id)};
 query.onchange=()=>{fillProfiles(query.value);started='';select(query.value)};
 config.onchange=()=>{if(scope.value==='atlas'){root.selectConfiguration?.(config.value);root.requestConfiguration(config.value)}};
 $('unified-atlas-scope').onchange=()=>{settings();started='';if(scope.value==='atlas')native(query.value)};
 scope.onchange=()=>{++epoch;started='';settings();root.hidden=true;if(scope.value==='atlas')native(query.value);else $('summary-atlas-progress').textContent='Reference settings changed. Apply once to load this reference scope.'};
 $('summary-atlas-pause').onclick=()=>{if(paused){paused=false;started='';native(query.value)}else paused=true};
 $('summary-atlas-run').onclick=async()=>{if(formalBusy)return;formalBusy=true;++epoch;$('summary-atlas-run').disabled=true;try{const options={atlas_query_id:query.value,organisms:$('unified-atlas-organisms').value,directions:$('unified-atlas-directions').value,reference_mode:scope.value,fingerprint_scope:$('unified-atlas-scope').value,configuration:config.value,include_integrated:$('unified-atlas-integrated').checked};const job=await createUnified({options});privateLink(job,$('summary-atlas-private'));await run(job,root,(e,target,id)=>window.LCMExploreDetail(e,target,id))}catch(error){$('summary-atlas-progress').textContent=error.message}finally{formalBusy=false;$('summary-atlas-run').disabled=false}};
 
 window.LCMExploreRanking={select,cache:loaded};U.ensureFingerprintSummary=select;
 const studySearch=searchableStudy($('ranking-study'));
 const sharedHost=document.createElement('section');sharedHost.className='panel shared-query-panel';controls.before(sharedHost);sharedHost.append(controls);
 function positionQuery(){const ranking=onRanking(),target=document.querySelector('[data-browse-panel="'+(ranking?'ranking':'fingerprints')+'"]');if(target&&sharedHost.parentElement!==target){target.prepend(sharedHost)}sharedHost.hidden=!ranking&&document.querySelector('[data-browse-tab=fingerprints]')?.getAttribute('aria-selected')!=='true';}
 window.addEventListener('LCM:explore-route',positionQuery);positionQuery();
 const requested=new URLSearchParams(location.hash.split('?')[1]||'').get('profile');fillProfiles(requested||M.find(m=>m.source_family==='cers2_18tissues_2025'&&/bone marrow/i.test(m.context_display))?.id||M[0].id);settings();
 window.addEventListener('LCM:explore-route',()=>{const p=new URLSearchParams(location.hash.split('?')[1]||'');if(p.get('mode')==='fingerprints')select(p.get('profile')||window.LCMCurrentQueryProfile||window.LCMLastRankingProfile)});
 if(location.hash.startsWith('#explore')&&/mode=fingerprints/.test(location.hash))select(requested);
}
