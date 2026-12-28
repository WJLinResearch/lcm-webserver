// First paint and initialization feedback; no analysis or stored input access.
const pages=()=>[...document.querySelectorAll('[data-page]')],loading=document.getElementById('app-loading'),form=document.getElementById('analyze-form'),example=document.getElementById('comparison-example');
let ready=false;form.inert=true;if(example)example.disabled=true;
function route(){if(ready)return;const requested=location.hash.slice(1).split('?')[0]||'home',id=({analyze:'analysis',upload:'analysis',documentation:'docs','reference-layers':'datasets'})[requested]||requested;for(const page of pages())page.hidden=page.id!==id;}
window.addEventListener('hashchange',route);route();
window.addEventListener('LCM:interactive',()=>{ready=true;loading.hidden=true;form.inert=false;if(example)example.disabled=false;});
window.addEventListener('LCM:load-error',()=>{loading.textContent='LCM could not load. Refresh this page to retry.';});
setTimeout(()=>{if(!ready)loading.textContent='Still loading LCM… The server may be starting. Please keep this page open.';},8000);
