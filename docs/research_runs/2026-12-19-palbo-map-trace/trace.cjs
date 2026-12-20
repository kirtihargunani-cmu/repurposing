/* Trace the exact pinned export's display functions without a browser. Run with Node 18+. */
const fs = require('node:fs');
const vm = require('node:vm');
const path = require('node:path');
const {createHash} = require('node:crypto');
const assert = require('node:assert/strict');
const [input, output] = process.argv.slice(2);
const bytes = fs.readFileSync(input);
const sha256 = createHash('sha256').update(bytes).digest('hex');
assert.equal(sha256, '66ea19ccfa07399536c5b009a170247be11fc60d5c1d23e3ab97d9789a891e8a');
const html = bytes.toString('utf8');
const payload = html.match(/<script id="payload" type="application\/json">([\s\S]*?)<\/script>/)[1];
const js = html.match(/<script>([\s\S]*?)<\/script>/)[1];
const data = JSON.parse(payload);

// Record the SVG tree and the HTML the inspector emits. No layout or pixel simulation.
class NodeRecord {
  constructor(tag) { this.tag = tag; this.children = []; this.attr = {}; this.events = {}; this.style = {}; }
  append(...nodes) { this.children.push(...nodes); }
  replaceChildren() { this.children = []; }
  setAttribute(k,v) { this.attr[k] = String(v); }
  addEventListener(k,f) { this.events[k] = f; }
  querySelectorAll() { return []; } // Row/search interaction is outside this trace.
  scrollTo() {}
}
const dom = {};
for (const match of html.matchAll(/\bid="([A-Za-z][\w-]*)"/g)) dom[match[1]] = new NodeRecord('html');
dom.payload.textContent = payload;
const context = vm.createContext({
  document:{getElementById: id => dom[id] || null, createElementNS: (_,tag) => new NodeRecord(tag), addEventListener() {}},
  window:{addEventListener(){},matchMedia:() => ({matches:false})}
});
vm.runInContext(js,context,{timeout:10000});
const run = code => vm.runInContext(code,context,{timeout:10000});
const plain = markup => markup.replace(/<[^>]*>/g,' ').replace(/\s+/g,' ').trim();
const result = {input:path.basename(input),sha256,
  default:{state:JSON.parse(run('JSON.stringify(state)')),legend:plain(dom.legend.innerHTML),
    coverage:dom.coverage.textContent,inspector:plain(dom.details.innerHTML)}, maps:{}, inspectors:{}};
for (const [id,m] of Object.entries(data.maps)) {
  run('changePath('+JSON.stringify(id)+')');
  const paired = g => g.kind === 'landmark' && g.z != null && g.e != null;
  const opposite = g => paired(g) && g.z*g.e < 0;
  const screened = g => opposite(g) && Math.abs(g.z) >= 1.96 && Math.abs(g.e) >= 1;
  const groups = dom.overlay.children.map(box => {
    const members = box.attr['data-genes'].split(',').map(i=>data.genes[i]);
    const child = tag => box.children.find(el=>el.tag===tag);
    const siteMembers = members.filter(g => g.sites.some(s=>s.n>0)).map(g=>g.symbol);
    assert.equal(Boolean(child('circle')), Boolean(siteMembers.length));
    return {label:child('text').textContent, members:members.map(g=>g.symbol),
      call:child('title').textContent.split(' · ')[1], called:members.filter(g=>paired(g)&&g.z*g.e!==0).map(g=>g.symbol),
      siteMembers};
  });
  const partial = groups.filter(g=>g.called.length && g.called.length < g.members.length);
  const all = [...new Set(m.genes)].map(i=>data.genes[i]);
  const weak = all.filter(opposite).sort((a,b)=>Math.abs(a.e)-Math.abs(b.e));
  result.maps[id] = {name:m.name,genes:all.length,paired:all.filter(paired).length,
    opposite:weak.length,aboveScreen:all.filter(screened).length,
    weak:weak.slice(0,3).map(g=>({symbol:g.symbol,z:g.z,e:g.e})),
    sites:all.flatMap(g=>g.sites.filter(s=>s.n>0)).length,siteProteins:all.filter(g=>g.sites.some(s=>s.n>0)).map(g=>g.symbol),
    drawnBoxes:groups.length,dotted:groups.filter(g=>g.siteMembers.length).length,
    partlyCalledBoxes:partial.length,partlyCalledGreen:partial.filter(g=>g.call==='Potential reversal').length,
    partialGreenExamples:partial.filter(g=>g.call==='Potential reversal').slice(0,8),
    partialDotExamples:groups.filter(g=>g.siteMembers.length&&g.siteMembers.length<g.members.length).slice(0,6)};
}
run('changePath("hsa04110")');
const cell=result.maps.hsa04110;
const geneId = symbol => Object.keys(data.genes).find(id=>data.genes[id].symbol===symbol);
for (const symbol of new Set(['CDK4','CDK6','RB1','CDK1',cell.weak[0].symbol])) {
  run('chooseGene('+JSON.stringify(geneId(symbol))+')');
  result.inspectors[symbol] = plain(dom.details.innerHTML);
}
const family = cell.partialGreenExamples.find(g=>g.members.includes('CDK4')) || cell.partialGreenExamples[0];
if (family) {
  const ids=family.members.map(geneId);
  const box=dom.overlay.children.find(n=>n.attr['data-genes']===ids.join(','));
  box.events.click();
  result.clickedBox = {members:family.members, detail:plain(dom.details.innerHTML)};
}
dom.infer.checked=true;
dom.infer.onchange({target:dom.infer});
result.inferred = {legend:plain(dom.legend.innerHTML),coverage:dom.coverage.textContent,
  cellCycleInferredPairs:data.maps.hsa04110.genes.filter(id=>{
    const g=data.genes[id];return g.kind==='best inferred'&&g.z!=null&&g.e!=null;}).length};
run('drawTable()');
result.inferred.daggerRows=(dom.tablewrap.innerHTML.match(/ †<\/td>/g)||[]).length;
result.wells = data.wells;
result.selectionText=plain(html.match(/<strong>Pathways and boxes<\/strong>(.*?)<\/p>/)[1]);
result.companionText=plain(html.match(/<strong>Independent evidence<\/strong>(.*?)<\/p>/)[1]);
fs.writeFileSync(output,JSON.stringify(result,null,2)+'\n');
