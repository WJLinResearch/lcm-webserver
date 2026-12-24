export const MAX_FILE_BYTES = 12 * 1024 * 1024;
const numeric = /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/;

export function readCsv(input, delimiter=',') {
  const text = input.replace(/^\uFEFF/, '').replace(/\r\n?/g, '\n');
  const records = [];
  let fields = [], value = '', line = 1, start = 1, quoted = false, closed = false;
  function addField() {
    fields.push(value);
    value = '';
    closed = false;
  }
  function addRow() {
    addField();
    if (fields.some(field => field.trim()) || fields.length > 1) records.push({line:start, fields});
    fields = [];
    start = line + 1;
  }
  for (let i = 0; i < text.length; i++) {
    const char = text[i];
    if (quoted) {
      if (char === '"' && text[i + 1] === '"') {
        value += '"';
        i++;
      } else if (char === '"') {
        quoted = false;
        closed = true;
      } else {
        value += char;
        if (char === '\n') line++;
      }
      continue;
    }
    if (char === '\n') {
      addRow();
      line++;
    } else if (char === delimiter) {
      addField();
    } else if (char === '"' && !value && !closed) {
      quoted = true;
    } else if (char === '"' || closed) {
      throw new Error(`Invalid quote on line ${line}.`);
    } else {
      value += char;
    }
  }
  if (quoted) throw new Error(`Unclosed quote in the row starting on line ${start}.`);
  if (fields.length || value || closed) addRow();
  if (!records.length) throw new Error('The file is empty.');
  const columns = records[0].fields.map(field => field.trim());
  return {columns, rows:records.slice(1)};
}

export function lipidColumn(columns) {
  return columns.findIndex(field => ['lipid', 'lipid_name'].includes(field.toLowerCase()));
}

export function hasNumber(value, positive) {
  const text = value.trim();
  const number = Number(text);
  return numeric.test(text) && Number.isFinite(number) && (!positive || number > 0);
}

export function checkCsv({columns, rows}, mode, roles = new Map()) {
  const errors = [];
  const warnings = [];
  const lipid = lipidColumn(columns);
  const flags = rows.filter(row => row.fields.length !== columns.length);
  if (columns.some(column => !column)) errors.push('Every column needs a name.');
  if (new Set(columns).size !== columns.length) errors.push('Remove duplicate column names.');
  if (columns.length > 65) errors.push('Use at most 65 columns for the local web interface.');
  if (!rows.length || rows.length > 5000) errors.push('Include 1–5,000 data rows for the local web interface.');
  if (lipid < 0) errors.push('Add a lipid or lipid_name column.');
  else if (columns.filter(name => ['lipid', 'lipid_name'].includes(name.toLowerCase())).length > 1)
    errors.push('Keep exactly one lipid annotation column.');
  if (flags.length) errors.push(`Column count differs from the header on line(s) ${flags.slice(0, 5).map(row => row.line).join(', ')}.`);
  let values, controls = [], treatments = [];
  if (mode === 'log2FC') {
    values = [columns.findIndex(column => column.toLowerCase() === 'log2fc')];
    if (values[0] < 0) errors.push('Add a log2FC column for log₂ fold changes.');
  } else if (mode === 'quantities') {
    values = ['control','treatment'].map(column => columns.indexOf(column));
    if (values.some(index => index < 0)) errors.push('Add columns named control and treatment.');
  } else {
    controls = columns.filter((name, i) => i !== lipid && roles.get(name) === 'control');
    treatments = columns.filter((name, i) => i !== lipid && roles.get(name) === 'treatment');
    values = [...controls, ...treatments].map(name => columns.indexOf(name));
    if (!controls.length || !treatments.length) errors.push('Assign at least one control and one treatment column.');
    else if (controls.length < 2 || treatments.length < 2) warnings.push('A group has fewer than two samples. This limits estimates of biological variability.');
  }
  let checked = 0;
  if (!errors.length) {
    const excluded = [];
    const seen = new Set();
    let repeats = 0;
    for (const row of rows) {
      const name = row.fields[lipid].trim();
      if (!name || !values.every(index => hasNumber(row.fields[index], mode !== 'log2FC'))) {
        excluded.push(row.line);
        continue;
      }
      if (seen.has(name)) repeats++;
      seen.add(name);
      checked++;
    }
    if (!checked) errors.push('No rows have a lipid name and usable numerical values.');
    else if (excluded.length) {
      const numbers = excluded.slice(0, 6).join(', ');
      warnings.push(`${excluded.length} row(s) lack a lipid name or usable values. First affected lines: ${numbers}.`);
    }
    if (repeats) warnings.push(`${repeats} repeated lipid annotation(s). Review these entries before analysis.`);
    if (checked > 0 && checked < 15) warnings.push('Fewer than 15 valid input rows. The lipid species fingerprint requires at least 15 shared lipid species.');
  }
  return {errors, warnings, checked, controls, treatments};
}

export function writeCsv(rows) {
  const encode = value => {
    const field = String(value ?? '');
    return /[",\n\r]/.test(field) ? '"' + field.replaceAll('"', '""') + '"' : field;
  };
  return rows.map(row => row.map(encode).join(',')).join('\n') + '\n';
}

export function readDelimited(input){const line=input.replace(/^\uFEFF/,'').split(/\r?\n/,1)[0];return readCsv(input,line.includes('\t')?'\t':',')}
