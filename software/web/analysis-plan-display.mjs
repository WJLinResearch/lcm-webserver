// Presentation of an existing plan only; no eligibility or scoring is inferred.
export function planSelectionCounts(plan,selectedIDs){
 const supported=plan.configurations.filter(c=>c.compatible),states=plan.states||[];
 const selected=[...new Set(selectedIDs||states.filter(s=>s.status!=='Not selected').map(s=>s.configuration))];
 const eligible=selected.filter(id=>supported.some(c=>c.configuration===id));
 const runnable=eligible.filter(id=>states.some(s=>s.configuration===id&&['Pending','Scored'].includes(s.status)));
 const unavailable=selected.filter(id=>!runnable.includes(id)).map(id=>({configuration:id,reason:plan.configurations.find(c=>c.configuration===id)?.reason||states.find(s=>s.configuration===id&&s.reason)?.reason||'No eligible reference in the selected context'}));
 return {supported:supported.length,selected:selected.length,inputEligible:eligible.length,runnable:runnable.length,unavailable};
}
export function supportedFingerprintsHelp(count){
 return 'Supported fingerprints are the configurations identified by LCM as technically eligible from this input’s data structure, measurement scale, lipid annotations and available features. '+(Number.isFinite(count)?`For this input, ${count} supported means that ${count} of the 58 configurations meet these input requirements. `:'The supported count is assessed across all 58 configurations. ')+'All eligible fingerprints requests all technically supported configurations; a custom selection requests only the selected subset. Reference eligibility, shared-feature overlap and QC are assessed separately. Summary log2 fold changes do not supply the sample quantities required for percentage or aggregate Amount fingerprints.';
}
