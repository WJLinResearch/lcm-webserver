// Display labels only; canonical option values and all mappings are preserved.
const presentation = await fetch('/api/presentation').then(r=>{if(!r.ok)throw Error('Lipid group labels unavailable');return r.json()});
export const lipidGroups=presentation.lipid_groups||{};
export const lipidGroupLabel=id=>lipidGroups[id]?.label||id;
export function labelGroupOptions(root=document){
 for(const select of root.querySelectorAll('select'))for(const option of select.options){
  const group=lipidGroups[option.value];if(!group)continue;
  if(option.textContent!==group.label)option.textContent=group.label;
  option.title=group.registry_definition;
 }
}
labelGroupOptions();
new MutationObserver(records=>{for(const record of records)if(record.type==='childList'&&[...record.addedNodes].some(n=>n.nodeType===1&&(n.matches?.('option,select')||n.querySelector?.('select')))){labelGroupOptions();break}}).observe(document.body,{childList:true,subtree:true});
