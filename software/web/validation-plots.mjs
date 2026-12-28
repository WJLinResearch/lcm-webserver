// Render existing benchmark summary values; no benchmark or statistical calculation.
const esc=x=>String(x).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const cohortName=c=>c==='Fixed98'?'Development cohort':'External validation cohort';
const methodName={Original_source_balanced:'Species Amount',Uniform_random:'Random ranking',Maximum_shared_lipids:'Shared-lipid overlap',Eligible_source_count:'Eligible study count',Best_single_reference:'Best individual profile'};
export function refineValidation(V){
 const root=document.getElementById('validation-content');
 const old=root.querySelector('details.panel');if(!old)return;
 function figure(metric,title,percent){
  const fmt=v=>percent?(100*v).toFixed(1)+'%':v.toFixed(3),bar=v=>Math.max(0,v)*300;
  let body='';
  ['Fixed98','External39'].forEach((co,i)=>{
   const rows=['Original_source_balanced','Uniform_random'].map(method=>V.baselines.find(r=>r.cohort===co&&r.method===method));
   body+=`<text x="14" y="${38+112*i}" font-weight="600">${cohortName(co)} (${rows[0].queries} queries)</text>`;
   rows.forEach((row,j)=>{const y=52+112*i+31*j,value=row[metric];body+=`<text x="14" y="${y+15}" font-size="12">${methodName[row.method]}</text><rect x="145" y="${y}" width="${bar(value)}" height="21" rx="3" fill="${j?'#b1b7b3':'#89769f'}"><title>${esc(cohortName(co)+' · '+methodName[row.method]+': '+fmt(value))}</title></rect><text x="${152+bar(value)}" y="${y+15}" font-size="12">${fmt(value)}</text>`})
  });
  return `<article class="chart-card"><h3>${title}</h3><svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 287" role="img" aria-label="${title}: Species Amount and random ranking in two cohorts" style="font-family:Arial,sans-serif;fill:#254650"><title>${title}; fixed cohort denominators</title>${body}<line x1="145" x2="445" y1="269" y2="269" stroke="#9cb4b6"/>${[0,.5,1].map(x=>`<text x="${145+300*x}" y="283" text-anchor="middle" font-size="11">${percent?100*x+'%':x}</text>`).join('')}</svg></article>`;
 }
 const plots=document.createElement('section');plots.className='validation-plots';plots.setAttribute('aria-label','Validation overview figures');
 const intervals=['Fixed98','External39'].map(co=>V.CI.find(r=>r.cohort===co&&r.balance==='query'&&r.metric==='Top10_enrichment'&&r.input_mode==='standard_user_upload'&&r.reference==='Standard')).filter(Boolean);
 const xmax=Math.max(3,...intervals.map(r=>r.CI_high))*1.12,scale=x=>200+x/xmax*440;
 const forest=`<article class="chart-card" style="grid-column:1/-1"><h3>Enrichment over random ranking</h3><svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 760 210" role="img" aria-label="Source-family clustered 95% enrichment intervals" style="font-family:Arial,sans-serif;fill:#254650"><title>Existing Top-10 enrichment estimates and source-family clustered 95% intervals</title><line x1="${scale(1)}" x2="${scale(1)}" y1="25" y2="150" stroke="#7c9397" stroke-dasharray="5"/>${intervals.map((r,i)=>{const y=58+66*i;return `<text x="8" y="${y}" font-size="14">${cohortName(r.cohort)}</text><line x1="${scale(r.CI_low)}" x2="${scale(r.CI_high)}" y1="${y-5}" y2="${y-5}" stroke="#89769f" stroke-width="4"/><circle cx="${scale(r.estimate)}" cy="${y-5}" r="6" fill="#89769f"/><text x="200" y="${y+20}" font-size="12">${r.estimate.toFixed(3)}× · 95% interval ${r.CI_low.toFixed(3)}–${r.CI_high.toFixed(3)}</text>`}).join('')}<text x="${scale(1)}" y="177" font-size="12" text-anchor="middle">1× random expectation</text></svg></article>`;
 plots.innerHTML=figure('Top10','Top-10 recovery',true)+figure('MRR','Mean reciprocal rank',false)+forest;
 root.querySelector('.panel').after(plots);
 old.innerHTML=`<summary>View all baseline comparisons</summary><p>Methods share the same candidate set, eligibility rules and source exclusions.</p><label class="baseline-cohort-label">Cohort<select id="baseline-cohort"><option value="External39">External validation cohort (39 queries)</option><option value="Fixed98">Development cohort (98 queries)</option></select></label><div class="table-scroll baseline-table" tabindex="0" role="region" aria-label="Baseline comparisons"><table><thead><tr><th>Method</th><th>Top-10</th><th>MRR</th></tr></thead><tbody></tbody></table></div>`;
 const select=old.querySelector('select');function render(){old.querySelector('tbody').innerHTML=V.baselines.filter(x=>x.cohort===select.value).map(x=>`<tr><td>${esc(methodName[x.method]||x.method)}</td><td>${(100*x.Top10).toFixed(1)}%</td><td>${x.MRR.toFixed(4)}</td></tr>`).join('')}
 select.onchange=render;render();
}
