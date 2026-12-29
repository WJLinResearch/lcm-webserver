window.addEventListener('hashchange',()=>{if(parent!==window)parent.postMessage({type:'LCM-classic-route',hash:location.hash},location.origin)});window.addEventListener('message',e=>{if(e.origin===location.origin&&e.source===parent&&e.data?.type==='LCM-classic-route'&&/^#[a-z0-9-]+$/.test(e.data.hash))location.hash=e.data.hash});
let reported='';function report(){if(parent!==window&&reported!==location.hash){reported=location.hash;parent.postMessage({type:'LCM-classic-route',hash:location.hash},location.origin)}}document.addEventListener('click',()=>queueMicrotask(report));window.addEventListener('popstate',report);if(parent!==window){const style=document.createElement('style');style.textContent='.topbar,.classic-notice{display:none}';document.head.append(style)}
let selectionEpoch=0;
window.addEventListener('message',async event=>{
  if(event.origin!==location.origin||event.source!==parent||event.data?.type!=='LCM-classic-select-profile'||typeof event.data.profileId!=='string'||event.data.profileId.length>512)return;
  const epoch=++selectionEpoch;
  try{
    for(let n=0;!window.LCMClassic&&n<1200;n++){await new Promise(resolve=>setTimeout(resolve,50));if(epoch!==selectionEpoch)return}
    if(!window.LCMClassic)throw new Error('The profile workspace did not finish loading. Please reopen it.');
    if(epoch!==selectionEpoch)return;
    await window.LCMClassic.selectProfile(event.data.profileId);
  }catch(error){
    const status=document.getElementById('atlas-availability');
    if(status&&epoch===selectionEpoch)status.textContent=error.message;
  }
});

if(new URLSearchParams(location.search).get('embedded')==='ranking'){
 document.documentElement.classList.add('embedded-ranking');
 const style=document.createElement('style');style.textContent='.embedded-ranking .analysis-inputs,.embedded-ranking #analysis>.section-head,.embedded-ranking #explore>.section-head,.embedded-ranking #upload,.embedded-ranking footer{display:none!important}.embedded-ranking #analysis{padding-top:0}.embedded-ranking #atlas-profile-picker{display:none!important}.embedded-ranking .wrap{width:100%;padding-left:0;padding-right:0}';document.head.append(style);
}
