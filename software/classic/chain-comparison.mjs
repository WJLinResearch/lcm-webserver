// Optional chain comparisons. Amounts are aggregated before computing any response.
const sum=v=>v.reduce((a,b)=>a+b,0);
const mean=v=>sum(v)/v.length;
const meanLog=v=>mean(v.map(Math.log2));
const chainCounts={PC:2,PE:2,PI:2,PS:2,PG:2,PA:2,DG:2,TG:3,LPC:1,LPE:1,LPI:1,LPS:1,LPG:1,LPA:1,CE:1,FA:1};
const sphingo=new Set(['Cer','HexCer','Hex2Cer','SM']);
export function readChainAnnotation(name) {
 const match=name.trim().match(/^([A-Za-z][A-Za-z0-9]*)\s+(.+)$/);
 if(!match)return null;
 const [,cls,body]=match;
 if(!(cls in chainCounts)&&!sphingo.has(cls))return null;
 const parts=body.split(/[_/]/),resolved=parts.length>1;
 const chainPattern=/^(O-|P-)?([mdt])?(\d+):(\d+)(?:;O(\d*))?$/;
 const parsed=parts.map(p=>p.match(chainPattern));
 if(parsed.some(p=>!p))return null;
 const expected=sphingo.has(cls)?2:chainCounts[cls];
 if(resolved&&parts.length!==expected)return null;
 const linkage=parsed[0][1]??'';
 const carbon=sum(parsed.map(p=>+p[3])),bonds=sum(parsed.map(p=>+p[4]));
 const oxygen=sum(parsed.map(p=>p[5]!==undefined?+(p[5]||1):({m:1,d:2,t:3}[p[2]]??0)));
 // Match the atlas adapter's complete explicit-acyl eligibility. Single-chain
 // lysolipids and CE are resolved by their one reported chain; free FA is not
 // a lipid-bound chain. Ether partial-chain roles are not supplied by this adapter.
 const chains=linkage||cls==='FA'?[]:resolved?parsed.flatMap((p,i)=>sphingo.has(cls)&&i===0?[]:[[+p[3],+p[4]]]):expected===1?[[carbon,bonds]]:[];
 const scaffold=(sphingo.has(cls)?'Sphingolipid total':expected+'-chain total')+(linkage?' '+linkage:'')+(oxygen?' O'+oxygen:'');
 return {cls,carbon,bonds,chains,scaffold,resolved,parent:cls+' '+linkage+carbon+':'+bonds+(oxygen?';O'+oxygen:'')};
}
export function liveChainView(entries,config) {
 const [level,scope,group]=config.split('-');
 const amounts=new Map(),members=new Map(),unmatched=[];
 const parents=new Map();
 for(const [name,groups,provided] of entries){
  const annotation=provided??readChainAnnotation(name);
  if(!annotation){unmatched.push(name);continue;}
  const existing=parents.get(annotation.parent)??new Set();existing.add(annotation.resolved?'resolved':'sum');parents.set(annotation.parent,existing);
  if(level==='sum'&&existing.size>1)throw new Error('Mixed sum-composition and molecular-species rows represent '+annotation.parent+'. Remove overlapping measurements before pooling.');
  const {cls,carbon,bonds,scaffold,chains}=annotation;
  const coordinates=level==='sum'?[[carbon,bonds]]:chains;
  if(!coordinates.length){unmatched.push(name);continue;}
  for(const [c,d] of coordinates){
   const value=group==='composition'?c+':'+d:group==='length'?'C'+c:'Double Bond Number '+d;
   const key=(scope==='class'?cls+'|':'')+(level==='sum'&&group==='composition'?scaffold+' · ':'')+value;
   const previous=amounts.get(key)??groups.map(values=>values.map(()=>0));
   groups.forEach((values,g)=>values.forEach((value,i)=>previous[g][i]+=value));amounts.set(key,previous);
   members.set(key,[...(members.get(key)??[]),name]);
  }
 }
 const vectors=[...amounts.values()];
 const full=vectors.length?[0,1].map(g=>vectors[0][g].map((_,i)=>sum(vectors.map(v=>v[g][i])))):null;
 return {amounts,full,members,unmatched};
}
export function compareLiveChain(left,right,config,mode) {
 const keys=[...left.amounts.keys()].filter(k=>right.amounts.has(k)).sort();
 const minimum=config.endsWith('-composition')?5:3;
 const quantities={},compositionRows={},raw=[];
 if(!keys.length)return {score:null,rows:[],shared_features:0,minimum_features:minimum,status:'insufficient_features',quantities,compositionRows};
 const sources=[left,right].map(view=>{
  const shared=[0,1].map(g=>view.amounts.get(keys[0])[g].map((_,i)=>sum(keys.map(k=>view.amounts.get(k)[g][i]))));
  return keys.map(key=>{
   const x=view.amounts.get(key);
   const response=totals=>meanLog(x[1])-meanLog(totals[1])-meanLog(x[0])+meanLog(totals[0]);
   const percentage=totals=>x.map((v,g)=>mean(v.map((a,i)=>100*a/totals[g][i])));
   return {a:x.map(v=>2**meanLog(v)),e:meanLog(x[1])-meanLog(x[0]),study:response(view.full),matched:response(shared),full:percentage(view.full),shared:percentage(shared)};
  });
 });
 keys.forEach((key,i)=>{
  const q=sources[0][i],r=sources[1][i];
  raw.push([key,mode==='abundance'?q.e:q[mode],mode==='abundance'?r.e:r[mode]]);
  quantities[key]=[...q.a,...q.shared,...r.a,...r.shared];
  compositionRows[key]=[key,q.study,r.study,q.matched,r.matched,...q.full,...r.full,...q.shared,...r.shared];
 });
 const counts={};if(config.includes('-class-'))for(const key of keys)counts[key.split('|')[0]]=(counts[key.split('|')[0]]??0)+1;
 let dot=0,qs=0,rs=0;
 for(const [key,q,r] of raw){const w=1/(counts[key.split('|')[0]]??1);dot+=w*q*r;qs+=w*q*q;rs+=w*r*r;}
 const norm=Math.sqrt(qs*rs),score=keys.length>=minimum&&norm>1e-14?Math.max(-1,Math.min(1,dot/norm)):null;
 return {score,rows:raw,shared_features:keys.length,minimum_features:minimum,status:keys.length<minimum?'insufficient_features':score===null?'zero_composition_response':'eligible',quantities,compositionRows};
}
