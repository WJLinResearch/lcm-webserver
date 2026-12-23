// Presentation vocabulary only. API enums, membership and numeric QC are unchanged.
export const qcLabel=value=>value==='failed'?'QC not met':String(value??'');
export const qcText=value=>String(value??'')
  .replace(/failed signal QC/gi,'did not meet signal QC')
  .replace(/failed reproducibility QC/gi,'did not meet reproducibility QC')
  .replace(/failed (?:biological )?QC/gi,'QC not met')
  .replace(/\bQC (?:failed|failure)\b/gi,'QC not met')
  .replace(/\bfailed\b/gi,'not met');
export function qcTree(value){
 if(Array.isArray(value))return value.map(qcTree);
 if(value&&typeof value==='object')return Object.fromEntries(Object.entries(value).map(([k,v])=>[k==='failed'?'QC not met':k,qcTree(v)]));
 return typeof value==='string'?qcText(qcLabel(value)):value;
}
