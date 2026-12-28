// Presentation exports shared by result plots and selected-profile heatmaps.
export function downloadBlob(name, blob) {
  const url = URL.createObjectURL(blob);
  const anchor = document.createElement('a');
  anchor.href = url;
  anchor.download = name;
  anchor.hidden = true;
  document.body.append(anchor);
  anchor.click();
  // Keep the URL alive while Safari/embedded browsers begin reading the file.
  setTimeout(() => { anchor.remove(); URL.revokeObjectURL(url); }, 60000);
}

function figureSVG(source) {
  const node = source.cloneNode(true);
  const box = source.viewBox.baseVal;
  const width = box.width || source.width.baseVal.value || source.getBoundingClientRect().width;
  const height = box.height || source.height.baseVal.value || source.getBoundingClientRect().height;
  if (!(width > 0 && height > 0)) throw new Error('The figure has no exportable dimensions.');
  node.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  node.setAttribute('width', width);
  node.setAttribute('height', height);
  return { text: new XMLSerializer().serializeToString(node), width, height };
}

export async function downloadFigure(source, name, format) {
  const { text, width, height } = figureSVG(source);
  const svg = new Blob([text], { type: 'image/svg+xml;charset=utf-8' });
  if (format === 'SVG') { downloadBlob(name + '.svg', svg); return; }
  const url = URL.createObjectURL(svg);
  try {
    const image = new Image();
    await new Promise((resolve, reject) => {
      image.onload = resolve;
      image.onerror = () => reject(new Error('The SVG could not be rendered as PNG. Try SVG download.'));
      image.src = url;
    });
    const canvas = document.createElement('canvas');
    canvas.width = Math.ceil(width * 2);
    canvas.height = Math.ceil(height * 2);
    const context = canvas.getContext('2d');
    if (!context) throw new Error('PNG export is unavailable in this browser. Try SVG download.');
    context.fillStyle = 'white'; context.fillRect(0, 0, canvas.width, canvas.height);
    context.drawImage(image, 0, 0, canvas.width, canvas.height);
    const blob = await new Promise(resolve => canvas.toBlob(resolve, 'image/png'));
    if (!blob) throw new Error('PNG export did not produce a file. Try SVG download.');
    downloadBlob(name + '.png', blob);
  } finally { URL.revokeObjectURL(url); }
}

export function signedHeatColor(value, maximum) {
  if (value === null || !Number.isFinite(value)) return '#d9dfe2';
  const weight = Math.min(Math.abs(value) / (maximum || 1), 1);
  const endpoint = value < 0 ? [33, 102, 172] : [178, 24, 43];
  return '#' + endpoint.map(channel => Math.round(255 + (channel - 255) * weight).toString(16).padStart(2, '0')).join('');
}
