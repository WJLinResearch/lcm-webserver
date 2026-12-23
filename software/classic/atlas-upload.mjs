import {liveChainView,readChainAnnotation} from './chain-comparison.mjs?v=cloud-run-v1';
const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length,ml=a=>mean(a.map(Math.log2));
const keyOf=keys=>[...keys].sort().join('\x1f');
const panelHash=async keys=>[...new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(keyOf(keys))))].map(b=>b.toString(16).padStart(2,'0')).join('').slice(0,20);
const add=(a,b)=>a.map((v,g)=>v.map((x,i)=>x+b[g][i]));
const totals=v=>v.length?v[0].map((g,j)=>g.map((_,i)=>sum(v.map(x=>x[j][i])))):null;
const caches=new Map();
async function readPayload(url){
 for(let attempt=0;attempt<3;attempt++){
  try{
   const reply=await fetch(url);
   if(!reply.ok){const error=new Error('Reference summaries could not load. Please retry.');error.permanent=reply.status<500&&reply.status!==429;throw error;}
   return /\bgzip\b/i.test(reply.headers.get('content-encoding')||'')?await reply.json():await new Response(reply.body.pipeThrough(new DecompressionStream('gzip'))).json();
  }catch(error){if(error.permanent||attempt===2)throw error;await new Promise(resolve=>setTimeout(resolve,250*(attempt+1)));}
 }
}
function displayUnit(value){return (value||'Source units').replace('ug/millioncells','µg/10⁶ cells').replace('pmol/mgdrytissue','pmol/mg dry tissue').replace('pmol/mgprotein','pmol/mg protein').replace('nmol/mgprotein','nmol/mg protein').replace('ug/mgtissue','µg/mg tissue').replace('umol/gwettissue','µmol/g wet tissue').replace('nmol/ml','nmol/mL');}
async function load(name,identity,runtime){
 if(runtime?.load)return runtime.load(name,identity);
 if(!caches.has(name))caches.set(name,(async()=>{
  const value=await readPayload('upload-reference/'+name+'.json.gz?v=upload-atlas');
  if(value.atlas_sha256!==identity)throw new Error('The upload reference and atlas versions differ. Refresh this page.');
  return value;
 })().catch(e=>{caches.delete(name);throw e;}));
 // Bound the mobile cache; selected views are loaded as needed.
 if(caches.size>3)caches.delete(caches.keys().next().value);
 return caches.get(name);
}
function molecular(name){
 const a=readChainAnnotation(name);if(!a||(!a.resolved&&a.chains.length!==1))return null;
 let body=name.trim().split(/\s+/).slice(1).join('');
 const sphingo=['Cer','HexCer','Hex2Cer','SM'].includes(a.cls);
 let chains=body.split(/[_/]/).map(chain=>chain.replace(/^([mdt])(\d+:\d+)(.*)$/,(_,prefix,value,tail)=>value+tail+(tail.includes(';O')?'':';O'+({m:1,d:2,t:3}[prefix]))));
 if(!sphingo)chains.sort((a,b)=>a.localeCompare(b,'en',{numeric:true}));
 body=chains.join(sphingo?'/':'_');
 return a.cls+'|'+body;
}
function molecularCoordinate(key){
 const [cls,...parts]=key.split('|');
 return molecular(cls+' '+parts.map(p=>p.replace(/^[AB](?=\d)/,'')).join(parts.some(p=>p.startsWith('B'))?'/':'_'));
}
function queryView(effects,amounts,fingerprint,config,quantification){
 const poolable=['molar_quantity','molar_composition'].includes(quantification);
 if(config){
  if(!amounts.size)throw new Error('Chain composition requires control and experimental quantities; fold changes alone cannot be pooled.');
  if(!poolable)throw new Error('Chain composition requires molar quantities or molar composition.');
  const v=liveChainView([...amounts].map(([name,x])=>[name,x]),config);
  return {...v,originalCount:v.amounts.size,effects:new Map([...v.amounts].map(([k,x])=>[k,ml(x[1])-ml(x[0])])),poolable:true};
 }
 const responses=new Map(),values=new Map(),unmatched=[],overlap=new Map();
 if(fingerprint==='S2'&&amounts.size){
  const forms=new Map();for(const[name]of amounts){const a=readChainAnnotation(name);if(!a)continue;const f=forms.get(a.parent)||new Set();f.add(a.resolved?'molecular':'sum');forms.set(a.parent,f);if(f.size>1)throw new Error('Overlapping sum-composition and molecular-species measurements for '+a.parent+'. Remove overlapping rows.');}
 }
 for(const [name,e] of effects){
  const annotation=readChainAnnotation(name);
  const key=fingerprint==='S2'?molecular(name):annotation?.parent;
  if(!key){unmatched.push(name);continue;}
  if(annotation){
   const forms=overlap.get(key)||new Set();forms.add(annotation.resolved?'molecular':'sum');overlap.set(key,forms);
   if(forms.size>1)throw new Error('Overlapping sum-composition and molecular-species measurements for '+key+'. Remove overlapping rows.');
  }
  if(amounts.has(name)){
   if(annotation?.resolved&&fingerprint!=='S2'&&!poolable)throw new Error('Pooling molecular species requires compatible molar quantities.');
   values.set(key,values.has(key)?add(values.get(key),amounts.get(name)):amounts.get(name));
  } else {
   if(fingerprint!=='S2'&&annotation?.resolved){unmatched.push(name);continue;}
   if(responses.has(key))throw new Error('Multiple annotations map to '+key+'. Supply non-overlapping quantities or resolve the duplicate.');
   responses.set(key,e);
  }
 }
 for(const [k,x]of values)responses.set(k,ml(x[1])-ml(x[0]));
 const original=totals(fingerprint==='S2'?[...amounts].filter(([name])=>readChainAnnotation(name)).map(([,x])=>x):[...values.values()]);
 return {effects:responses,amounts:values,full:original,originalCount:fingerprint==='S2'?new Set([...amounts.keys()].map(name=>readChainAnnotation(name)?.parent).filter(Boolean)).size:values.size,unmatched,poolable};
}
function summarize(view,keys){
 const common=totals(keys.map(k=>view.amounts.get(k)).filter(Boolean));
 return Object.fromEntries(keys.map(k=>{
  const x=view.amounts.get(k);
  if(!x)return[k,{e:view.effects.get(k),a:[null,null],full:[null,null],shared:[null,null]}];
  const effect=t=>ml(x[1])-ml(t[1])-ml(x[0])+ml(t[0]);
  const pct=t=>x.map((g,j)=>mean(g.map((v,i)=>100*v/t[j][i])));
  return[k,{e:ml(x[1])-ml(x[0]),a:x.map(g=>2**ml(g)),study:view.poolable?effect(view.full):null,
   matched:view.poolable?effect(common):null,full:view.poolable?pct(view.full):[null,null],shared:view.poolable?pct(common):[null,null]}];
 }));
}
export async function compareAtlasUpload({effects,amounts,repeats},options,profiles,identity,runtime){
 const fingerprint=options.fingerprint||'S1',config=options.chain_config,mode=options.similarity_mode||'abundance';
 const name=config||fingerprint;
 const library=await load(name,identity,runtime);
 const needPanels=fingerprint==='C1'||mode==='matched';

 const input=queryView(effects,amounts,fingerprint,config,options.quantification);
 if(fingerprint==='C1'&&(!input.poolable||!input.amounts.size))throw new Error('Lipid class pooling requires compatible control and experimental molar quantities.');
 if(mode!=='abundance'&&(!input.poolable||!input.amounts.size))throw new Error('Percentage scoring requires compatible control and experimental molar quantities.');
 if(!input.effects.size)throw new Error('No supported lipid annotations remain for this fingerprint. Review the input format and structural resolution.');
 const matched=new Set();
 const calculate=async record=>{
  const ref=library.references[record.id]||{rows:{},parents:[],eligible:false};
  const molecularMap=fingerprint==='S2'?new Map(Object.keys(ref.rows).map(k=>[k,molecularCoordinate(k)])):null;
  let keys=molecularMap?[...molecularMap.keys()].filter(k=>input.effects.has(molecularMap.get(k))).sort():[...input.effects.keys()].filter(k=>Object.hasOwn(ref.rows,k)).sort();
  const parents=fingerprint==='C1'?[...input.effects.keys()].filter(k=>ref.parents.includes(k)).sort():keys;
  const hash=needPanels?await panelHash(parents):null;
  let panel=null;
  if(hash&&ref.panel_hashes?.includes(hash)&&ref.panel_file){
    const payload=await (runtime?.readPayload??readPayload)('upload-reference/'+ref.panel_file+'?v=upload-atlas');
    if(payload.atlas_sha256!==identity)throw new Error('Reference panel version mismatch.');
    panel=payload.panels[hash];
  }
  let qview=input,refRows=ref.rows;
  if(molecularMap)qview={...input,effects:new Map(keys.map(k=>[k,input.effects.get(molecularMap.get(k))])),amounts:new Map(keys.filter(k=>input.amounts.has(molecularMap.get(k))).map(k=>[k,input.amounts.get(molecularMap.get(k))]))};
  let reason=null;
  if(fingerprint==='C1'){
   if(!panel)reason='reference_panel_statistics_unavailable';
   else {
    keys=panel.keys;refRows=panel.rows;
    const a=new Map();for(const parent of parents){const cls=parent.split(' ')[0];if(!keys.includes(cls))continue;const x=input.amounts.get(parent);a.set(cls,a.has(cls)?add(a.get(cls),x):x);}
    qview={...input,amounts:a,effects:new Map([...a].map(([k,x])=>[k,ml(x[1])-ml(x[0])]))};
   }
  }
  if(mode==='matched'&&!panel)reason='shared_panel_statistics_unavailable';
  const minimum=config?(config.endsWith('-composition')?5:3):fingerprint==='C1'?3:15;
  const stats=keys.length?summarize(qview,keys):{};
  const rows=[],quantities={},compositionRows={};
  for(const k of keys){
   const q=stats[k],r=refRows[k]||Array(6).fill(null),rp=panel?.matched?.[k]||[null,null,null];
   matched.add(k);
   const qvalue=mode==='abundance'?q.e:q[mode];const rvalue=mode==='abundance'?r[0]:mode==='study'?r[5]:rp[0];
   if(!Number.isFinite(qvalue)||!Number.isFinite(rvalue))reason??='baseline_quantities_unavailable';
   rows.push([k,qvalue,rvalue]);
   quantities[k]=[...q.a,...q.shared,r[1],r[2],rp[1],rp[2]];
   compositionRows[k]=[k,q.study??null,r[5],q.matched??null,rp[0],...q.full,r[3],r[4],...q.shared,rp[1],rp[2]];
  }
  if(!ref.eligible)reason='reference_QC';
  if(keys.length<minimum&&!reason)reason='insufficient_features';
  let score=null;
  if(!reason){
   const counts={};if(config?.includes('-class-'))for(const k of keys)counts[k.split('|')[0]]=(counts[k.split('|')[0]]||0)+1;
   let dot=0,qq=0,rr=0;for(const[k,q,r]of rows){const w=1/(counts[k.split('|')[0]]||1);dot+=w*q*r;qq+=w*q*q;rr+=w*r*r;}
   const norm=Math.sqrt(qq*rr);if(norm>1e-14)score=Math.max(-1,Math.min(1,dot/norm));else reason='zero_response_norm';
  }
  return {reference_id:record.id,profile:record.comparison_label||record.context,score,rows,shared_features:keys.length,minimum_features:minimum,
   status:reason||'eligible',quantities,compositionRows,units:{queryUnit:({molar_quantity:'Molar amount',molar_composition:'Molar composition',relative_intensity_proxy:'Relative signal'}[options.quantification]||'Source units')+' · unit not specified',referenceUnit:displayUnit(record.unit)},
   poolCounts:[input.originalCount,ref.pool_count??null]};
 };
 const results=[];for(let i=0;i<profiles.length;i+=8)results.push(...await Promise.all(profiles.slice(i,i+8).map(calculate)));
 results.sort((a,b)=>(b.score??-Infinity)-(a.score??-Infinity));
 return {results,matched:matched.size,repeats,total:input.effects.size,unmatched:input.unmatched,mode,fullAtlas:true};
}
