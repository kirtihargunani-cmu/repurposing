/* Inspect the standalone explorer with Node and Playwright. No network needed.
   Set CHROMIUM_PATH to a system Chromium if Playwright has no bundled browser. */
const fs = require('node:fs');
const path = require('node:path');
const {pathToFileURL} = require('node:url');
const {createHash} = require('node:crypto');
const assert = require('node:assert/strict');
const {chromium} = require('playwright');

async function audit(page, html) {
  await page.route(/^https?:/, route => route.abort());
  await page.goto(pathToFileURL(path.resolve(html)).href);
  await page.locator('#overlay g.hit').first().waitFor();
  const text = sel => page.locator(sel).innerText();
  const result = {
    input: path.basename(html),
    sha256: createHash('sha256').update(fs.readFileSync(html)).digest('hex'),
    initial: {path: await page.locator('#path').inputValue(), layer: await page.locator('#layer').inputValue(),
      inferred: await page.locator('#infer').isChecked(), legend: await text('#legend'),
      selected: await text('#geneTitle'), inspector: await text('#details'), coverage: await text('#coverage'),
      methodsOpen: await page.locator('#methods').evaluate(el => el.open)},
    maps: {}, inspectors: {}
  };
  assert.equal(result.sha256, '66ea19ccfa07399536c5b009a170247be11fc60d5c1d23e3ab97d9789a891e8a');
  const ids = await page.locator('#path option').evaluateAll(nodes => nodes.map(n => n.value));
  for (const id of ids) {
    await page.locator('#path').selectOption(id);
    result.maps[id] = await page.evaluate((id) => {
      const {maps, genes} = JSON.parse(document.getElementById('payload').textContent);
      const m = maps[id], all = [...new Set(m.genes)].map(id => genes[id]);
      const paired = g => g.kind === 'landmark' && g.e != null && g.z != null;
      const opposite = g => paired(g) && g.z * g.e < 0;
      const screened = g => opposite(g) && Math.abs(g.z) >= 1.96 && Math.abs(g.e) >= 1;
      const observed = g => g.sites.some(s => s.n > 0);
      const boxes = [...document.querySelectorAll('#overlay g.hit')].map(node => {
        const members = node.dataset.genes.split(',').map(g => genes[g]);
        const siteMembers = members.filter(observed).map(g => g.symbol);
        if (!!node.querySelector('circle') !== !!siteMembers.length) throw Error('Dot trace failed');
        return {label: node.querySelector('text').textContent, members: members.map(g => g.symbol),
          call: node.querySelector('title').textContent.split(' · ')[1],
          called: members.filter(g => paired(g) && g.z * g.e !== 0).map(g => g.symbol), siteMembers};
      });
      const partial = boxes.filter(b => b.called.length && b.called.length < b.members.length);
      const dotted = boxes.filter(b => b.siteMembers.length);
      const traced = all.filter(opposite).sort((a,b) => Math.abs(a.e) - Math.abs(b.e));
      return {name: m.name, genes: all.length, measuredPairs: all.filter(paired).length,
        opposite: traced.length, passMagnitudeScreen: all.filter(screened).length,
        weakExamples: traced.slice(0,3).map(g => ({symbol:g.symbol,z:g.z,e:g.e})),
        sites: all.flatMap(g => g.sites.filter(s => s.n)).length, siteProteins: all.filter(observed).map(g => g.symbol),
        drawnBoxes: boxes.length, dottedBoxes: dotted.length,
        partlyObservedBoxes: partial.length, partialGreen: partial.filter(b => b.call === 'Potential reversal').length,
        partlyObservedGreenExamples: partial.filter(b => b.call === 'Potential reversal').slice(0,8),
        markerOnSubsetExamples: dotted.filter(b => b.siteMembers.length < b.members.length).slice(0,4),
        measuredLegend: document.querySelector('#coverage').textContent};
    }, id);
  }
  await page.locator('#path').selectOption('hsa04110');
  async function search(symbol) {
    await page.locator('#search').fill(symbol);
    await page.locator('#matches button').first().click();
    assert.equal(await text('#geneTitle'), symbol);
    return text('#details');
  }
  const cell = result.maps.hsa04110;
  for (const name of new Set(['CDK4','RB1','CDK1',cell.weakExamples[0].symbol])) {
    result.inspectors[name] = await search(name);
  }
  const group = cell.partlyObservedGreenExamples.find(g => g.called.length === 1) || cell.partlyObservedGreenExamples[0];
  if (group) {
    const box = page.locator('#overlay g.hit').filter({has: page.locator('title', {hasText: group.members.join(', ')+' ·'})}).first();
    await box.focus();
    await box.press('Enter');
    const uncalled = group.members.find(g => !group.called.includes(g));
    for (const symbol of [group.called[0],uncalled]) {
      await page.locator('#member').selectOption({label:symbol});
      result.inspectors['group '+symbol] = await text('#details');
    }
    result.groupTrace = group;
  }
  await page.locator('#infer').check();
  result.inferredCoverage = await text('#coverage');
  result.inferredLegend = await text('#legend');
  await page.locator('#tableTab').click();
  result.inferredDaggerRows = await page.locator('#tablewrap tbody tr').evaluateAll(rows =>
    rows.filter(r => r.cells[2].textContent.includes('†')).length);
  await page.locator('#methods summary').click();
  result.methods = await text('#methods .method-columns');
  return result;
}

(async () => {
  const [input, output] = process.argv.slice(2);
  const browser = await chromium.launch({executablePath: process.env.CHROMIUM_PATH || undefined});
  try {
    const page = await browser.newPage({viewport:{width:1280,height:900}});
    fs.writeFileSync(output, JSON.stringify(await audit(page, input), null, 2)+'\n');
  } finally { await browser.close(); }
})().catch(e => {console.error(e); process.exitCode = 1;});
