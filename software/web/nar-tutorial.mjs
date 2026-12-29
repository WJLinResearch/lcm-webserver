const $=id=>document.getElementById(id);
const defaultCase='decr2';
let exampleEpoch=0;const exampleCache=new Map();
window.addEventListener('LCM:clear',()=>{++exampleEpoch;});
async function exampleData(key){
 if(!exampleCache.has(key)){
  const pending=(async()=>{const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),30000);try{const r=await fetch('/api/example?case='+key,{signal:controller.signal}),e=await r.json();if(!r.ok)throw Error(e.error||'Could not load the example. Try again.');return e}catch(e){throw Error(e.name==='AbortError'?'Example loading timed out. Select the example again to retry.':e.message)}finally{clearTimeout(timer)}})().catch(e=>{exampleCache.delete(key);throw e});
  exampleCache.set(key,pending);
 }return exampleCache.get(key);
}
async function loadCase(key,run=false){
 const epoch=++exampleEpoch,originalInput=$('csv-input').value;
 $('analysis-message').textContent='Loading '+key.toUpperCase()+' example…';
 let e;try{e=await exampleData(key)}catch(error){if(epoch!==exampleEpoch)return;throw error}
 if(epoch!==exampleEpoch||$('csv-input').value!==originalInput)return;
 $('analysis-message').textContent='';
 location.hash='analyze';const o=e.options;$('upload-file').value='';if($('upload-column-mapping'))$('upload-column-mapping').hidden=true;
 if(!$('unified-scope')){$('analysis-scope').value='single';$('analysis-mode').value='manual';$('analysis-mode').dispatchEvent(new Event('change'));}
 $('input-mode').value=o.input_mode;$('species').value=o.species;$('direction').value=o.direction;if($('unified-scope')){$('unified-scope').value='selected';window.LCMSelection?.reset();$('unified-scope').dispatchEvent(new Event('change'));}$('quantification').value=o.quantification;
 $('configuration').value=o.configuration;$('reference').value=o.reference_mode;$('query-source').value=o.query_source;
 window.LCMInputLabel=(key==='decr2'?'DECR2 example':'CERS2 example');$('csv-input').value=e.csv;$('known-failed').checked=false;$('units-verified').checked=false;$('paired').checked=false;
 $('controls').value='';$('treatments').value='';$('sample-metadata').value='';$('qc-seed').value='0';
 let note=$('loaded-example-note');if(!note){note=document.createElement('p');note.id='loaded-example-note';note.className='micro';$('csv-input').closest('label').after(note)}note.textContent='Illustrative example · '+(key==='decr2'?'DECR2 · Human · LOF':'CERS2 · Mouse · LOF')+' · Species Amount · '+(e.csv.trim().split(/\r?\n/).length-1)+' input lipid rows. The source study is excluded from matching.';
 if(key==='cers2'&&$('unified-scope')){$('unified-scope').value='all';$('unified-scope').dispatchEvent(new Event('change'));note.textContent=note.textContent.replace('Species Amount','All supported fingerprints');}
 $('csv-input').dispatchEvent(new Event('input',{bubbles:true}));
 await window.LCMRefreshCompatibility?.();
 $('configuration').value=o.configuration;
 if(run)$('analyze-form').requestSubmit();
}
function install(){
 if(!window.LCMUsabilityReady){setTimeout(install,50);return;}
 const anchor=$('load-example');if(!anchor||document.getElementById('real-cers2'))return;
 for(const [key,label] of [['cers2','Load CERS2 example']]){
  const b=document.createElement('button');b.id='real-'+key;b.type='button';b.className='button';b.textContent=label;b.onclick=()=>loadCase(key).catch(e=>{$('analysis-message').textContent=e.message});anchor.after(b);
 }
 const originalLoader=anchor.onclick;
 anchor.textContent='Load DECR2 example';anchor.onclick=()=>{return loadCase(defaultCase,false).catch(e=>{$('analysis-message').textContent=e.message});};
 if(location.hash.includes('example=decr2'))loadCase('decr2');else if(location.hash.includes('example=cers2'))loadCase('cers2');
}
window.addEventListener('LCM:ready',install);install();

window.addEventListener('hashchange',()=>{if(!document.getElementById('real-cers2'))return;const key=location.hash.includes('example=decr2')?'decr2':location.hash.includes('example=cers2')?'cers2':null;if(key)loadCase(key).catch(e=>{$('analysis-message').textContent=e.message});});
