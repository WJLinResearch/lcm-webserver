// Shared CSV-to-response conversion; used by browser and server.
import {hasNumber, lipidColumn} from './csv.mjs';
const meanLog=values=>values.reduce((sum,value)=>sum+Math.log2(value),0)/values.length;

export function csvResponses(upload) {
  const {table, options} = upload;
  const lipid = lipidColumn(table.columns);
  const summary = options.mode === 'log2FC';
  const find = name => table.columns.indexOf(name);
  const response = table.columns.findIndex(name => name.toLowerCase() === 'log2fc');
  const controls = (options.controls ?? ['control']).map(find);
  const treatments = (options.treatments ?? ['treatment']).map(find);
  const valuesByLipid = new Map();
  const amountsByLipid = new Map();
  const repeats = new Set();
  for (const row of table.rows) {
    const name = row.fields[lipid]?.trim();
    if (!name) continue;
    if (valuesByLipid.has(name)) repeats.add(name);
    const groups = summary ? [[response]] : [controls, treatments];
    const values = groups.map(indices => indices.map(i => row.fields[i]?.trim()));
    const valid = values.flat().every(value => value && hasNumber(value, !summary));
    const effect = !valid ? null : summary ? Number(values[0][0]) : meanLog(values[1]) - meanLog(values[0]);
    valuesByLipid.set(name, effect);
    if (valid && !summary) amountsByLipid.set(name, values.map(group=>group.map(Number)));
  }
  for (const name of repeats) { valuesByLipid.delete(name); amountsByLipid.delete(name); }
  return {effects: new Map([...valuesByLipid].filter(([, value]) => value !== null)), repeats: repeats.size, amounts:amountsByLipid};
}

