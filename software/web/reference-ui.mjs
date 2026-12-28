const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
export function configurationRows(rows,data,cid='S1|abundance') {
 const c=data.configurations[cid];
 if(!c)return rows;
 return rows.map(r=>{const [QC_status,formal,strict,exploratory,technical,features]=c.profiles[r.id];
  return {...r,QC_status,formal,strict,exploratory,technical,features,coverage_warning:!!data.coverage_warning_profiles[r.id]};});
}
export function referenceMetrics(rows,metric,configuration='Species / Amount') {
 const standard=rows.filter(r=>r.formal),n=key=>rows.filter(r=>r[key]).length;
 const qc=['passed','failed','unknown'].map(s=>rows.filter(r=>r.QC_status===s).length);
 return `<div class="browse-result-count"><strong>${rows.length}</strong><span>matching profiles</span><button type="button" class="tip" data-reference-count-help aria-label="About profile counts, reference eligibility and QC">?</button></div><template data-reference-count-details>
 <p><strong>Table context: ${esc(configuration)}</strong></p><p>Counts describe the profiles matching the current filters, not the number of scored comparisons. When multiple fingerprints are selected, these statistics use this table context.</p>
 <h3>Gene reference sets</h3><table class="reference-help-table"><thead><tr><th>Reference set</th><th>Profiles</th></tr></thead><tbody><tr><td>Standard</td><td>${n('formal')}</td></tr><tr><td>Strict</td><td>${n('strict')}</td></tr><tr><td>Exploratory</td><td>${n('exploratory')}</td></tr></tbody></table><p>Standard uses the main inclusion criteria; Strict applies strict inclusion and QC criteria; Exploratory uses broader gene reference criteria.</p><p>These sets overlap and must not be added. Gene reference eligibility requires an established genetic target and functional direction, fingerprint-specific technical eligibility, and tier-specific inclusion criteria. Atlas membership alone does not establish gene reference eligibility.</p>
 <h3>Technical eligibility</h3><p><strong>${n('technical')}</strong> technically eligible; <strong>${rows.length-n('technical')}</strong> ineligible for this fingerprint. Technical eligibility does not establish QC pass or successful pair scoring.</p>
 <h3>Biological QC</h3><table class="reference-help-table"><thead><tr><th>QC status</th><th>Profiles</th></tr></thead><tbody><tr><td>Passed</td><td>${qc[0]}</td></tr><tr><td>Not met</td><td>${qc[1]}</td></tr><tr><td>Unknown</td><td>${qc[2]}</td></tr></tbody></table><p>QC unknown is not QC passed. A profile may pass QC and still lack gene reference eligibility.</p>
 <p>Standard coverage within these filters: ${new Set(standard.map(r=>r.gene)).size} gene labels · ${new Set(standard.map(r=>r.species)).size} organisms · ${new Set(standard.map(r=>r.source_family)).size} source families. Membership and QC vary across fingerprints.</p></template>`;
}
export function referenceCounts(data,cid) {
 const c=data.configurations[cid]?.counts;
 return c?{formal:c.Standard,strict:c.Strict,exploratory:c.Exploratory}:null;
}
export function shortConfiguration(label) {
 return label.replace('Lipid species','Species').replace('Lipid molecular species','Molecular species').replace('Lipid class abundance','Class').replace('Lipid class response (median log2FC) / Response (median log2FC)','Class / Response').replace(' / Response (median log2FC)',' / Response');
}
