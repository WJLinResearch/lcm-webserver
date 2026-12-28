// Reuse the existing same-origin guides inside the main website shell.
export async function loadInlineGuides(){
 await Promise.all(['tutorial','api-doc'].map(async name=>{
  const target=document.getElementById(name);if(!target)return;
  try{
   const response=await fetch('/'+name);if(!response.ok)throw Error('Guide unavailable');
   const doc=new DOMParser().parseFromString(await response.text(),'text/html');
   const nodes=[...doc.body.children].filter(e=>!['SCRIPT','STYLE'].includes(e.tagName)&&!(e.tagName==='A'&&e.getAttribute('href')==='/'));
   target.replaceChildren(...nodes);
   target.querySelectorAll('a').forEach(a=>{if(['/tutorial','/api-doc'].includes(a.getAttribute('href')))a.setAttribute('href','#'+a.getAttribute('href').slice(1))});
  }catch(error){target.replaceChildren();const h=document.createElement('h1');h.textContent=name==='tutorial'?'Tutorial':'API guide';const p=document.createElement('p');p.className='warning';p.textContent='Could not load this guide. Reload the page to retry.';target.append(h,p)}
 }));
}
