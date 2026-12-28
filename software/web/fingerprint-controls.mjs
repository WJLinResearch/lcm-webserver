// Presentation-only selectors for the existing registry; selection opens saved results.
export function fingerprintControls(host,registry,value,onChange){
 let current=value;
 const option=(value,label)=>{const o=document.createElement('option');o.value=value;o.textContent=label;return o};
 function render(){
  const [base,mode]=current.split('|'),family=/^S[12]$/.test(base)?'species':/^C[12]$/.test(base)?'classes':'chains';
  host.replaceChildren();const tabs=document.createElement('nav');tabs.className='fingerprint-detail-tabs';tabs.setAttribute('role','tablist');tabs.setAttribute('aria-label','Fingerprint families');
  for(const [id,label] of [['species','Lipid species'],['classes','Lipid classes'],['chains','Chain composition']]){const b=document.createElement('button');b.type='button';b.textContent=label;b.setAttribute('role','tab');b.setAttribute('aria-selected',String(id===family));b.onclick=()=>choose(id==='species'?'S1':id==='classes'?(mode==='response'?'C2':'C1'):'sum-pooled-composition',mode);b.onkeydown=e=>{if(!['ArrowLeft','ArrowRight','Home','End'].includes(e.key))return;e.preventDefault();const all=[...tabs.children],i=all.indexOf(b),n=e.key==='Home'?0:e.key==='End'?2:(i+(e.key==='ArrowLeft'?-1:1)+3)%3;all[n].click();host.querySelectorAll('[role=tab]')[n].focus({preventScroll:true})};tabs.append(b)}host.append(tabs);
  const fields=document.createElement('div');fields.className='fingerprint-detail-fields';host.append(fields);
  const select=(label,items,selected,change)=>{const l=document.createElement('label');l.textContent=label;const s=document.createElement('select');for(const [v,t] of items)s.append(option(v,t));s.value=selected;s.onchange=()=>change(s.value);l.append(s);fields.append(l);return s};
  if(family==='species')select('Structural resolution',[['S1','Lipid species (sum composition)'],['S2','Lipid molecular species']],base,b=>choose(b,mode));
  if(family==='chains'){
   const [level,scope,coordinate]=base.split('-');
   select('Structural resolution',[['sum','Sum composition'],['individual','Individual acyl chains']],level,v=>choose([v,scope,coordinate].join('-'),mode));
   select('Class grouping',[['pooled','Pool across classes'],['class','Compare by class']],scope,v=>choose([level,v,coordinate].join('-'),mode));
   select('Chain feature',[['composition','Chain composition'],['length','Chain length'],['bonds','Double Bond Number']],coordinate,v=>choose([level,scope,v].join('-'),mode));
  }
  const representations=[['abundance','Abundance change'],['study','Full-panel Percentage (%)'],['matched','Shared-panel Percentage (%)'],...(family==='species'?[]:[['response','Response']])];
  select('Similarity mode',representations,mode,m=>choose(family==='classes'?(m==='response'?'C2':'C1'):base,m));
 }
 function choose(base,mode){let cid=base+'|'+mode;if(!registry.some(c=>c.id===cid))cid=base+'|abundance';if(!registry.some(c=>c.id===cid))return;current=cid;onChange(cid);render()}
 render();return {setValue(value){current=value;render()}};
}
