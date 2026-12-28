import {classify} from './fingerprint-summary.mjs';
// The executed job plan is authoritative; later edits to the upload form do not
// expand an archived result's selectable fingerprints or trigger new analyses.
export function resultConfigurations(entries,registry){
 const allowed=new Set(entries.filter(e=>['Scored','Pending','Failed'].includes(classify(e,e.eligibility).status)).map(e=>e.configuration));
 return registry.filter(c=>allowed.has(c.id));
}
export function preferredResultConfiguration(configurations,previous){
 return configurations.some(c=>c.id===previous)?previous:configurations.some(c=>c.id==='S1|abundance')?'S1|abundance':configurations[0]?.id||null;
}
