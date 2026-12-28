// Display metadata only: immutable profile IDs and numerical results stay separate.
export const comparisonTitle = record => record.comparison_title || record.context || record.id;
export const comparisonLabel = record => record.comparison_label || comparisonTitle(record);
export const comparisonTarget = record => record.target_display || record.target || 'Compound';

function element(tag, text, className) {
  const node = document.createElement(tag);
  if (text !== undefined) node.textContent = text;
  if (className) node.className = className;
  return node;
}

function definitionList(fields) {
  const list = element('dl', undefined, 'metadata-fields');
  for (const [label, value] of Object.entries(fields || {})) {
    if (!value || value === 'Not reported') continue;
    if (label === 'Design notes' && (!value || value === 'See the source protocol for additional design details.')) continue;
    list.append(element('dt', label), element('dd', value));
  }
  return list;
}

export function profileDetails(record, heading = '', {showQC=true}={}) {
  const block = element('section', undefined, 'comparison-metadata');
  if (heading) block.append(element('h4', heading));
  block.append(element('p', comparisonLabel(record), 'metadata-title'));
  if (showQC && record.metadata_warning) {
    const warning = element('p', 'QC: '+(record.details?.QC||'unknown')+(/Observed lipid membership/.test(record.metadata_warning)?' · Coverage varies':''), 'metadata-warning');
    const help=element('details',undefined,'compact-context-help'),question=element('summary','?');question.setAttribute('aria-label','About profile QC and coverage');help.append(question,element('p',record.metadata_warning));warning.append(help);block.append(warning);
  }
  // Keep the overview brief; full study metadata remains in Source details.
  const provenanceFields={...record.details,...record.provenance};
  const links = element('p', undefined, 'metadata-links');
  (record.source_urls || []).forEach((url, i, all) => {
    if (!/^https?:\/\//i.test(url)) return;
    const link = element('a', all.length === 1 ? 'Original source ↗' : `Original source ${i + 1} ↗`);
    link.href = url;
    link.target = '_blank';
    link.rel = 'noopener';
    links.append(link);
  });
  block.append(links);
  const provenance = element('details', undefined, 'metadata-provenance');
  provenance.append(element('summary', 'Source details'), definitionList(provenanceFields));
  block.append(provenance);
  return block;
}

export function studyDetails(study) {
  const details = element('details', undefined, 'study-metadata');
  details.append(element('summary', 'Study details'), definitionList({
    'Citation': study.short_citation,
    'Article title': study.article_title,
    'Journal': study.journal,
    'Bibliographic verification': study.bibliographic_status,
    'DOI': study.article_dois?.join('; '),
    'Accession': study.accessions?.join('; '),
    'Recorded study identifier': study.legacy_name !== study.name ? study.legacy_name : null
  }));
  if (!study.article_title && !study.short_citation) details.append(element('p', 'Publication details are unavailable in the atlas metadata. Use the repository record and study identifier below.'));
  return details;
}
