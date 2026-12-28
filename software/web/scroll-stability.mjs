// Keep local controls in place while result panels and embedded content resize.
const embedded=parent!==window;
let pin=null,queued=false;
function clear(){pin=null;if(embedded)parent.LCMScrollStability?.clear()}
function topOf(node,frame){return node.getBoundingClientRect().top+(frame?.getBoundingClientRect().top||0)}
function captureNode(node,frame=null){
 if(!node?.isConnected)return;
 const top=topOf(node,frame);
 if(top<0||top>innerHeight)return;
 document.documentElement.style.minHeight=Math.ceil(scrollY+innerHeight)+'px';
 pin={node,frame,top,scroll:scrollY,until:performance.now()+(node.matches?.('select')?30000:1800)};schedule();
}
function restore(){
 queued=false;
 if(!pin||performance.now()>pin.until){pin=null;return}
 if(!pin.node.isConnected||!pin.node.getClientRects().length){if(Math.abs(scrollY-pin.scroll)>1)scrollTo({top:pin.scroll,behavior:'instant'});return}if(pin.frame&&!pin.frame.isConnected){pin=null;return}
 const delta=topOf(pin.node,pin.frame)-pin.top;
 if(Math.abs(delta)>1)scrollBy({top:delta,behavior:'instant'});
}
function schedule(){if(pin&&!queued){queued=true;requestAnimationFrame(restore)}}
// The embedded page shares this origin. Capture synchronously before focus changes
// the outer scroll position, instead of relying on a later postMessage delivery.
window.LCMScrollStability={capture:captureNode,clear:()=>{pin=null},refresh:schedule};
function capture(event){
 if(!event.isTrusted)return;
 const node=event.target.closest?.('summary,button,input[type=checkbox],input[type=radio],select');
 if(!node||node.matches('button[type=submit]')||node.closest('form')&&node.matches('button:not([type])'))return;
 if(event.type!=='pointerdown'&&pin?.node===node&&performance.now()<pin.until)return;
 if(embedded)parent.LCMScrollStability?.capture(node,frameElement);
 else captureNode(node);
 // Native mouse focus can otherwise scroll an auto-sized iframe into view.
 if(event.type==='pointerdown'&&event.pointerType==='mouse'&&node.matches('button')){
  event.preventDefault();node.focus({preventScroll:true});
 }
}
document.addEventListener('pointerdown',capture,true);
document.addEventListener('click',capture,true);
document.addEventListener('change',event=>{if(event.target.matches('select'))capture(event)},true);
document.addEventListener('keydown',event=>{if((['ArrowLeft','ArrowRight','Home','End'].includes(event.key)&&event.target.closest?.('[role=tab]'))||event.target.matches?.('select'))capture(event)},true);
for(const name of ['wheel','touchmove'])window.addEventListener(name,clear,{passive:true});
window.addEventListener('keydown',event=>{if(['PageUp','PageDown','Home','End','ArrowUp','ArrowDown',' '].includes(event.key)&&!event.target.closest?.('[role=tab]')&&!event.target.matches?.('select'))clear()},true);
window.addEventListener('scroll',schedule,{passive:true});
window.addEventListener('hashchange',()=>{clear();document.documentElement.style.minHeight=''})
const refresh=()=>{schedule();if(embedded)parent.LCMScrollStability?.refresh()};
new MutationObserver(refresh).observe(document.body,{subtree:true,childList:true,attributes:true,attributeFilter:['hidden','open','style','aria-selected','aria-pressed']});
new ResizeObserver(refresh).observe(document.body);
window.addEventListener('message',event=>{if(event.origin===location.origin&&event.data?.type==='LCM-frame-height')schedule()});
