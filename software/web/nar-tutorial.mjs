const $=id=>document.getElementById(id);
async function loadCase(key,run=true){
 const r=await fetch('/api/example?case='+key),e=await r.json();if(!r.ok)throw Error(e.error);
 location.hash='analyze';const o=e.options;
 $('analysis-scope').value='single';
 $('input-mode').value=o.input_mode;$('species').value=o.species;$('direction').value=o.direction;$('quantification').value=o.quantification;
 $('configuration').value=o.configuration;$('reference').value=o.reference_mode;$('query-source').value=o.query_source;
 $('csv-input').value=e.csv;$('known-failed').checked=false;$('units-verified').checked=false;$('paired').checked=false;
 $('controls').value='';$('treatments').value='';$('sample-metadata').value='';$('qc-seed').value='0';
 $('csv-input').dispatchEvent(new Event('input',{bubbles:true}));
 if(run)$('analyze-form').requestSubmit();
}
function install(){
 if(!window.LCMUsabilityReady){setTimeout(install,50);return;}
 const anchor=$('load-example');if(!anchor||document.getElementById('real-cers2'))return;
 for(const [key,label] of [['cers2','Run real CERS2 example'],['decr2','Run real DECR2 example']]){
  const b=document.createElement('button');b.id='real-'+key;b.type='button';b.className='button';b.textContent=label;b.onclick=()=>loadCase(key).catch(e=>{$('analysis-message').textContent=e.message});anchor.after(b);
 }
 const originalLoader=anchor.onclick;
 anchor.textContent='Load example';anchor.onclick=()=>{if($('input-mode').value==='samples')return originalLoader?.();return loadCase('cers2',false).catch(e=>{$('analysis-message').textContent=e.message});};
 if(location.hash.includes('example=decr2'))loadCase('decr2');else if(location.hash.includes('example=cers2'))loadCase('cers2');
}
window.addEventListener('LCM:ready',install);install();

window.addEventListener('hashchange',()=>{if(!document.getElementById('real-cers2'))return;const key=location.hash.includes('example=decr2')?'decr2':location.hash.includes('example=cers2')?'cers2':null;if(key)loadCase(key).catch(e=>{$('analysis-message').textContent=e.message});});
