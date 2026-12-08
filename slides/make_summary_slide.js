// Usage:
//   node make_summary_slide.js                      -> running deck: every specs/*.json, one slide each, ordered by result_id,
//                                                      written to opto_results_deck.pptx (new results are appended; earlier
//                                                      slides are rebuilt from their unchanged specs, so they stay the same)
//   node make_summary_slide.js specs/<result>.json  -> that result alone, as <result_id>.pptx
// Each slide: finding title, figure, results, method, provenance (16:9 wide).
const pptxgen = require('pptxgenjs'); const fs = require('fs'); const path = require('path');
const { applyTheme } = require('./apply_theme.js');   // writes the theme colours into the .pptx
// Requires: npm install pptxgenjs jszip
const HERE = __dirname;
const specFiles = process.argv[2] ? [path.resolve(process.argv[2])]
  : fs.readdirSync(path.join(HERE, 'specs')).filter(f => f.endsWith('.json')).map(f => path.join(HERE, 'specs', f));
const specs = specFiles.map(f => ({ file: f, S: JSON.parse(fs.readFileSync(f, 'utf8')) })).sort((a, b) => a.S.result_id.localeCompare(b.S.result_id));
const out = process.argv[2] ? path.join(HERE, specs[0].S.result_id + '.pptx') : path.join(HERE, 'opto_results_deck.pptx');
const THEME = { name: 'Result summary', headFontFace: 'Calibri', bodyFontFace: 'Calibri',
  colors: { dk1: '1F2328', lt1: 'FFFFFF', dk2: '243447', lt2: 'F1F3F6', accent1: '2F6FD6', accent2: 'D9472B', accent3: '5B6472',
            accent4: '8A94A3', accent5: 'C9CED6', accent6: '2E7D4F', hlink: '2F6FD6', folHlink: '6B4FA0' } };
const pres = new pptxgen(); pres.layout = 'LAYOUT_WIDE'; pres.theme = { headFontFace: 'Calibri', bodyFontFace: 'Calibri' };
pres.title = process.argv[2] ? specs[0].S.title : 'Opto-laminar results'; pres.author = 'SPE'; const C = pres.SchemeColor;
const W = 13.333, M = 0.5, FIG_H = 5.1, BOTTOM = 7.0, BOTTOM_WIDE = 7.2;
pres.defineSlideMaster({ title: 'RESULT_SUMMARY', background: { color: C.background1 },
  objects: [
    { placeholder: { options: { name: 'tag', type: 'body', x: M, y: 0.3, w: 8, h: 0.3, fontSize: 11, color: C.accent3, margin: 0, valign: 'middle' }, text: 'Project · animal · topic' } },
    { placeholder: { options: { name: 'rid', type: 'body', x: W - M - 4, y: 0.3, w: 4, h: 0.3, fontSize: 11, color: C.accent3, margin: 0, align: 'right', valign: 'middle' }, text: 'Result ID' } },
    { placeholder: { options: { name: 'title', type: 'title', x: M, y: 0.62, w: W - 2 * M, h: 0.75, fontSize: 28, bold: true, color: C.text2, margin: 0, valign: 'top', align: 'left' }, text: 'Finding, stated as a sentence' } },
  ] });
for (const { file: specFile, S } of specs) {
const s = pres.addSlide({ masterName: 'RESULT_SUMMARY' });
s.addText(S.project, { placeholder: 'tag' }); s.addText(S.result_id, { placeholder: 'rid' }); s.addText(S.title, { placeholder: 'title' });
// figure (keep aspect). Portrait/square figures: figure left, text + provenance right.
// Wide figures (aspect > 1.4): figure + caption + provenance down the left, result + method down the right.
const figFile = path.resolve(path.dirname(specFile), '..', S.figure);
const dims = (() => { const b = fs.readFileSync(figFile); return [b.readUInt32BE(16), b.readUInt32BE(20)]; })();
const aspect = dims[0] / dims[1], WIDE = aspect > 1.4, figY = 1.5;
const FIG_W_MAX = 7.4;                                    // very wide figures (aspect > 2) are capped so the text column keeps its width
const figW = Math.min((WIDE ? 3.7 : FIG_H) * aspect, WIDE ? FIG_W_MAX : 99), figH = figW / aspect;
s.addImage({ path: figFile, x: M, y: figY, w: figW, h: figH, objectName: 'Figure', altText: S.figure_caption });
const capH = WIDE ? 0.5 : BOTTOM - figY - figH - 0.08;
s.addText(S.figure_caption, { x: M, y: figY + figH + 0.08, w: figW, h: capH, fontSize: 10, italic: true, color: C.accent3, margin: 0, valign: 'top', isTextBox: true, objectName: 'Figure caption' });
const X = M + figW + 0.35, RW = W - M - X;
const head = (t, yy) => s.addText(t, { x: X, y: yy, w: RW, h: 0.3, fontSize: 14, bold: true, color: C.accent1, margin: 0, isTextBox: true, objectName: 'Header ' + t });
const resultsH = WIDE ? 2.65 : 2.3;
head('Result', figY);
s.addText(S.results.map((t, i) => ({ text: t, options: { bullet: true, breakLine: i < S.results.length - 1, paraSpaceAfter: 5 } })),
  { x: X, y: figY + 0.32, w: RW, h: resultsH, fontSize: WIDE ? 13 : 13.5, color: C.text1, margin: 0, valign: 'top', isTextBox: true, objectName: 'Results' });
let y = figY + resultsH + 0.42; head('Method', y);
const methodH = WIDE ? 1.2 : 0.62;
s.addText(S.method, { x: X, y: y + 0.32, w: RW, h: methodH, fontSize: 11.5, color: C.text1, margin: 0, valign: 'top', isTextBox: true, objectName: 'Method' });
const panel = WIDE ? { x: M, y: figY + figH + 0.08 + capH + 0.05, w: figW } : { x: X, y: y + 1.06, w: RW };
panel.h = (WIDE ? BOTTOM_WIDE : BOTTOM) - panel.y;
if (aspect > 2.6) panel.h = Math.min(panel.h, 1.45);       // extra-wide figures: keep the provenance box to its content
s.addShape(pres.shapes.RECTANGLE, { ...panel, fill: { color: C.background2 }, line: { type: 'none' }, objectName: 'Provenance panel' });
s.addText(S.meta.map(([k, v], i) => [{ text: k + '  ', options: { bold: true, color: C.text2 } }, { text: v, options: { color: C.text1, breakLine: i < S.meta.length - 1 } }]).flat(),
  { x: panel.x + 0.15, y: panel.y + 0.08, w: panel.w - 0.3, h: panel.h - 0.16, fontSize: 10, margin: 0, valign: 'top', paraSpaceAfter: 2, isTextBox: true, objectName: 'Provenance' });
s.addNotes(`${S.result_id}: ${S.title}\n\n${S.results.join('\n')}\n\nMethod: ${S.method}\n\n` + S.meta.map(([k, v]) => `${k}: ${v}`).join('\n'));
}
(async () => { await pres.writeFile({ fileName: out }); await applyTheme(out, THEME); console.log('wrote', out); })();
