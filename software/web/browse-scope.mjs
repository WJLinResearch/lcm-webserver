import {installAnalysisSelection} from './analysis-selection.mjs';
import {describeConfiguration} from './fingerprint-summary.mjs';
export function installBrowseScope({registry,U}){
 const $=id=>document.getElementById(id),config=$('filter-configurations'),oldLabel=config.closest('label');
 const host=document.createElement('section');host.id='browse-fingerprint-filter';host.className='browse-fingerprint-filter';host.setAttribute('aria-label','Browse fingerprint scope');
 host.innerHTML='<label>Fingerprint scope<select id="browse-fingerprint-scope"></select></label>';
 oldLabel.before(host);host.append(oldLabel);oldLabel.hidden=true;
 const scope=$('browse-fingerprint-scope'),note=document.createElement('p');note.className='micro';host.append(note);
 const help=(title,text)=>{$('context-help-title').textContent=title;$('context-help-body').textContent='Choose the fingerprints available in the comparison results below. When several are selected, use Viewing fingerprint to switch the displayed result. Profile-table QC and reference counts use the stated table context. '+text;$('context-help').showModal()};
 let publishing=false;
 const state=window.LCMBrowseFingerprintScope={ids:[],query(){return scope.value==='all'?{fingerprint_scope:'all'}:this.ids.length>1?{fingerprints:this.ids.join(',')}:{}},reset(){choices.setSelected(['S1|abundance'])}};
 const choices=installAnalysisSelection({registry,scopeElement:scope,configurationElement:config,integrationElement:null,referenceElement:null,help,onChange:()=>publish(true)});
 const selected=host.querySelector('.analysis-selection'),details=document.createElement('details');details.className='browse-fingerprint-choices';
 const summary=document.createElement('summary');summary.innerHTML='<span data-choice-count></span><span class="browse-choice-preview" data-choice-preview></span>';details.append(summary,selected);host.append(details);
 function publish(updateURL){
  publishing=true;state.ids=scope.value==='all'?registry.map(c=>c.id):choices.selected();
  const cid=state.ids.includes('S1|abundance')?'S1|abundance':state.ids[0]||'S1|abundance';config.value=cid;
  note.textContent=state.ids.length>1?'Table: '+describeConfiguration(cid).label:'';note.hidden=state.ids.length<=1;
  details.hidden=scope.value==='all';summary.querySelector('[data-choice-count]').textContent='Selected fingerprints ('+state.ids.length+')';
  const labels=[...new Set(state.ids.map(id=>describeConfiguration(id).family==='Class'?'Lipid classes':describeConfiguration(id).family))];
  summary.querySelector('[data-choice-preview]').textContent=state.ids.length===1?describeConfiguration(cid).label:labels.join(' · ');
  window.dispatchEvent(new Event('LCM:browse-fingerprint-scope'));
  if(updateURL)U.filterChanged();publishing=false;
 }
 function restore(){
  if(publishing)return;const params=new URLSearchParams(location.hash.split('?')[1]||'');
  if(params.get('fingerprint_scope')==='all'){if(scope.value==='all')return;scope.value='all';choices.refresh()}
  else{const ids=params.has('fingerprints')?params.get('fingerprints').split(',').filter(id=>registry.some(c=>c.id===id)):[config.value||'S1|abundance'];if(scope.value==='selected'&&JSON.stringify(ids)===JSON.stringify(state.ids))return;choices.setSelected(ids,{notify:false})}
  publish(false);
 }
 window.addEventListener('LCM:browse-filters',restore);config.addEventListener('change',()=>{if(!publishing)choices.setSelected([config.value||'S1|abundance'])});
 restore();publish(false);
}
