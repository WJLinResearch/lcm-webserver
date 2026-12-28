import '/scroll-stability.mjs';
import {qcLabel,qcText,qcTree} from './qc-display.mjs';
// Original CERS2 controls and layout retained;onlyaggregatevalues leave the server.
const $=id=>document.getElementById(id),esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
let view='species',reference='',loading=false,last,rerender=false;
function configuration(){if(view==='species')return ($('species-level').value==='molecular'?'S2':'S1')+'|abundance';if(view==='classes')return 'C1|abundance';const scope=$('acyl-scope').value==='carrier'?'class':'pooled';const grouping={chain:'composition',carbon:'length',doubleBonds:'bonds'}[$('acyl-grouping').value];return 'individual-'+scope+'-'+grouping+'|abundance'}
function format(x){return x===null||x===undefined?'Not available':Number(x).toFixed(4)}
function el(tag,text,className){const n=document.createElement(tag);if(text!==undefined)n.textContent=text;if(className)n.className=className;return n}
const id=$,quantityFormat=new Intl.NumberFormat('en',{maximumFractionDigits:2});function formatSigned(v){return v===null?'NA':(v>0?'+':'')+Number(v).toFixed(2)}
function renderDerivedBars(rows, display) {
  const chart = id('comparison-bars');
  chart.replaceChildren();
  const isResponse = display === 'response';
  const isFraction = display === 'fraction';
  const groupLabels = ['WT', 'KO'];
  const series = isResponse ? [
    {label: 'Query', color: 'query'},
    {label: 'Reference', color: 'reference'}
  ] : [
    {label: 'Query ' + groupLabels[0], color: 'query control'},
    {label: 'Query ' + groupLabels[1], color: 'query'},
    {label: 'Reference ' + groupLabels[0], color: 'reference control'},
    {label: 'Reference ' + groupLabels[1], color: 'reference'}
  ];
  id('comparison-legend').replaceChildren(...series.map(({label, color}) => el('span', label, color)));
  const format = value => value===null?'NA':isResponse ? formatSigned(value) : quantityFormat.format(value) + (isFraction ? '%' : '');
  const values = rows.map(row=>row.left.concat(row.right));
  const max = isFraction ? 100 : Math.max(0.001, ...values.flat().map(Math.abs));
  const fractionContext = 'of the shared eligible measurement panel';
  const comparison = 'Knockout (KO) vs wild type (WT)';
  id('result-scale').textContent = isResponse
    ? comparison + ' · log₂ fold change'
    : (isFraction ? 'Percentage ' + fractionContext : 'Amount (' + 'source units; geometric group means' + ')') + ' · ' + comparison;
  const ticks = isResponse ? [-max, 0, max] : [0, max / 2, max];
  const axis = id('comparison-axis');
  axis.hidden = !rows.length;
  axis.firstElementChild.replaceChildren(...ticks.map(value => el('span', format(value))));
  if (!rows.length) chart.append(el('p', 'No eligible measurements for this selection.', 'result-empty'));
  rows.forEach((row, index) => {
    const item = el('div', undefined, 'paired-bar-row');
    const valueBox = el('div', undefined, 'paired-value');
    const track = el('div', undefined, 'paired-track' + (isResponse ? ' signed' : ''));
    for (const [i, value] of values[index].entries()) {
      const {label, color} = series[i];
      if(value===null){valueBox.append(el('span','NA',color));continue;}
      const bar = el('i', undefined, color);
      const width = (isResponse ? 50 : 100) * Math.abs(value) / max;
      bar.style.width = width + '%';
      if (isResponse) bar.style.left = (value < 0 ? 50 - width : 50) + '%';
      track.append(bar);
      const formatted = format(value);
      const number = el('span', formatted, color);
      number.setAttribute('aria-label', label + ' ' + formatted);
      valueBox.append(number);
    }
    track.setAttribute('aria-hidden', 'true');
    item.append(el('strong', row.lipid), track, valueBox);
    chart.append(item);
  });
}
async function render(){if(loading){rerender=true;return}loading=true;try{const r=await fetch('/api/legacy/cers2?configuration='+encodeURIComponent(configuration())+(reference?'&reference='+encodeURIComponent(reference):'')+(view==='acyls'&&$('acyl-scope').value==='carrier'&&$('result-class').value?'&class='+encodeURIComponent($('result-class').value):''));const d=await r.json();if(!r.ok)throw Error(d.error);last=d;reference=d.reference;$('explorer-context').textContent='Bone marrow query ·18 tissues ·1 study · aggregate measured summaries';$('explorer-content').hidden=false;const current=d.ranking.find(x=>x.id===reference);$('reference-rank').innerHTML=[...d.ranking].sort((a,b)=>(b.score??-2)-(a.score??-2)).map((x,i)=>`<button type="button" data-reference="${esc(x.id)}" class="reference-choice" aria-pressed="${x.id===reference}"><span class="rank-position">${x.self?'—':i+1}</span><span>${esc(x.name)}${x.self?' (query)':''}</span><strong>${format(x.score)}</strong><small>${x.shared}shared</small></button>`).join('');$('reference-title').textContent='Tissue ranking';$('rank-method').textContent=configuration()+' ·descriptive within-study comparison';$('comparison-title').textContent='Bone marrow versus '+current.name;$('comparison-context').textContent='Reference/queryQC: '+d.QC.map(qcLabel).join(' / ')+';not External39 validation';$('comparison-score').textContent=format(current.score);$('comparison-support').textContent=current.shared+' shared features';$('exploratory-score').hidden=false;$('exploratory-score').textContent='Exploratory same-study comparison;not an independent gene identification test.';
 const classes=(view==='acyls'?d.available_classes:[...new Set(d.detail.rows.map(x=>x.lipid.split('|')[0].split(' ')[0]))]).sort();const selected=$('result-class').value;$('result-class').innerHTML='<option value="">All classes</option>'+classes.map(x=>`<option value="${esc(x)}">${esc(x)}</option>`).join('');if(classes.includes(selected))$('result-class').value=selected;let rows=d.detail.rows.filter(x=>!$('result-class').value||x.lipid.startsWith($('result-class').value+' ')||x.lipid.startsWith($('result-class').value+'|'));
 const mode=$('result-measure').value;const values=rows.map(x=>({...x,left:mode==='response'?[x.query_response]:mode==='quantity'?x.query_amount:x.query_shared,right:mode==='response'?[x.reference_response]:mode==='quantity'?x.reference_amount:x.reference_shared}));const lim=Math.max(.001,...values.flatMap(x=>x.left.concat(x.right).filter(y=>y!==null).map(Math.abs)));renderDerivedBars(values,mode);$('comparison-table').innerHTML='<tr><th>Feature</th><th>Query</th><th>Reference</th><th>Pair contribution</th></tr>'+values.map(x=>`<tr><td>${esc(x.lipid)}</td><td>${x.left.map(format).join(' / ')}</td><td>${x.right.map(format).join(' / ')}</td><td>${format(d.detail.pair.features.find(y=>y.lipid===x.lipid)?.contribution)}</td></tr>`).join('');$('score-inputs').hidden=view!=='acyls';$('score-inputs-table').innerHTML='<tr><th>Feature</th><th>Query response</th><th>Reference response</th></tr>'+rows.map(x=>`<tr><td>${esc(x.lipid)}</td><td>${format(x.query_response)}</td><td>${format(x.reference_response)}</td></tr>`).join('');$('acyl-heatmap').hidden=view!=='acyls';$('heatmap-legend').textContent='Signed feature response;missing data are not zero-filled.';$('heatmap-table').innerHTML='<tr><th>Feature</th><th>Query</th><th>Reference</th></tr>'+rows.map(x=>`<tr><td>${esc(x.lipid)}</td><td style="background:${x.query_response<0?'#ecd9d8':'#c8e7df'}">${format(x.query_response)}</td><td style="background:${x.reference_response<0?'#ecd9d8':'#c8e7df'}">${format(x.reference_response)}</td></tr>`).join('');$('pathway-context').hidden=view!=='classes';$('species-level-control').hidden=view!=='species';$('acyl-scope-control').hidden=$('acyl-grouping-control').hidden=view!=='acyls';
 }catch(e){$('explorer-context').textContent=e.message}finally{loading=false;if(rerender){rerender=false;render()}}}
for(const tab of document.querySelectorAll('#study-detail [data-view]')){tab.onclick=()=>{view=tab.dataset.view;for(const t of document.querySelectorAll('#study-detail [data-view]'))t.setAttribute('aria-selected',String(t===tab));render()};tab.onkeydown=e=>{const a=[...document.querySelectorAll('#study-detail [data-view]')];const i=a.indexOf(tab);const n={ArrowRight:(i+1)%a.length,ArrowLeft:(i+a.length-1)%a.length,Home:0,End:a.length-1}[e.key];if(n!==undefined){e.preventDefault();a[n].click();a[n].focus({preventScroll:true})}}}
for(const id of ['species-level','acyl-scope','acyl-grouping','result-class','result-measure'])$(id).onchange=render;
$('reference-rank').onclick=e=>{const b=e.target.closest('[data-reference]');if(b){reference=b.dataset.reference;render()}};
export async function openMeasurementDetail(){await render()}

if(new URLSearchParams(location.search).get('embedded')==='ranking'){
 document.body.classList.add('lcm-embedded-ranking');
 // Match the embedding frame to its content without a second document scroller.
 // Use the body extent, not document.scrollHeight (which includes the viewport).
 let pending=false,lastHeight=0;
 const notify=()=>{if(pending)return;pending=true;requestAnimationFrame(()=>{
  pending=false;
  const height=Math.ceil(document.body.getBoundingClientRect().height)+40;
  if(height!==lastHeight){lastHeight=height;parent.postMessage({type:'LCM-frame-height',height},location.origin)}
 })};
 new ResizeObserver(notify).observe(document.body);
 window.addEventListener('load',notify);window.addEventListener('resize',notify);
 document.fonts?.ready.then(notify);
 window.addEventListener('message',event=>{if(event.origin===location.origin&&event.source===parent&&event.data?.type==='LCM-frame-measure'){lastHeight=0;notify()}});
 notify();
}
