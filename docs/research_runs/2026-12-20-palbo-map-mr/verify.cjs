/* Trace the exact pinned export's display functions without a browser. Run with Node 18+. */
const fs = require('node:fs');
const vm = require('node:vm');
const path = require('node:path');
const {createHash} = require('node:crypto');
const assert = require('node:assert/strict');
const [input, cohortTable, output] = process.argv.slice(2);
const bytes = fs.readFileSync(input);
const sha256 = createHash('sha256').update(bytes).digest('hex');
const html = bytes.toString('utf8');
const payload = html.match(/<script id="payload" type="application\/json">([\s\S]*?)<\/script>/)[1];
const js = html.match(/<script>([\s\S]*?)<\/script>/)[1];
const data = JSON.parse(payload);

// Record the SVG tree and the HTML the inspector emits. No layout or pixel simulation.
class NodeRecord {
  constructor(tag) { this.tag = tag; this.children = []; this.attr = {}; this.events = {}; this.style = {}; }
  append(...nodes) { this.children.push(...nodes); }
  replaceChildren(...nodes) { this.children = nodes; }
  setAttribute(k,v) { this.attr[k] = String(v); }
  addEventListener(k,f) { this.events[k] = f; }
  querySelectorAll() { return []; } // Row/search interaction is outside this trace.
  scrollTo() {}
}
const dom = {};
for (const match of html.matchAll(/\bid="([A-Za-z][\w-]*)"/g)) dom[match[1]] = new NodeRecord('html');
dom.payload.textContent = payload;
dom['tumor-mr-data'].textContent=html.match(/<script id="tumor-mr-data" type="application\/json">([\s\S]*?)<\/script>/)[1];
dom['highlight-mr'].checked=true;

const context = vm.createContext({
  document:{getElementById: id => dom[id] || null, createElementNS: (_,tag) => new NodeRecord(tag), addEventListener() {}},
  window:{addEventListener(){},matchMedia:() => ({matches:false})}
});
vm.runInContext(js,context,{timeout:10000});
const run = code => vm.runInContext(code,context,{timeout:10000});
const plain = markup => markup.replace(/<[^>]*>/g,' ').replace(/\s+/g,' ').trim();
// Accept either the pinned full group_mr.tsv or its BRCA-LumA rows with header.
const rows=fs.readFileSync(cohortTable,'utf8').trim().split(/\r?\n/).slice(1).map(l=>l.split('\t')).filter(r=>r[0]==='BRCA-LumA');
const lookup=new Map(rows.map(r=>[r[1],{nes:+r[2],q:+r[5],size:+r[4]}]));
assert.equal(rows.length,1027);
assert.equal(lookup.size,1027);
assert.equal(rows.filter(r=>Number(r[5])<0.05).length,154);
const expected=Object.fromEntries(Object.entries(data.genes).filter(([id,g])=>lookup.has(g.symbol)).map(([id,g])=>[id,lookup.get(g.symbol)]));
assert.deepEqual(JSON.parse(dom['tumor-mr-data'].textContent),expected);
const mapCounts={};
for(const [id,m] of Object.entries(data.maps)){
 dom.path.onchange({target:{value:id}});
 const all=[...new Set(m.genes)];
 const hits=all.filter(i=>expected[i]?.q<.05);
 mapCounts[id]={pathway:m.name,tested:all.filter(i=>expected[i]).length,diseaseMRs:hits.map(i=>data.genes[i].symbol).sort()};
 for(const b of dom.overlay.children.filter(n=>n.tag==='g')){
   const ids=b.attr['data-genes'].split(',');
   const h=ids.filter(i=>hits.includes(i));
   const node=b.children.find(n=>n.attr.class==='mr-ring');
   assert.equal(node?.attr['data-mr-members']??'',h.join(','));
 }
}
const cells=mapCounts.hsa04110;
assert.deepEqual(cells.diseaseMRs,['E2F1','E2F2','E2F4','MYC']);
dom.path.onchange({target:{value:'hsa04110'}});
const fam=()=>dom.overlay.children.find(b=>b.attr['data-genes']?.split(',').some(i=>data.genes[i].symbol==='E2F1'));
const ring=()=>fam().children.find(n=>n.attr.class==='mr-ring');
assert.deepEqual(ring().attr['data-mr-members'].split(',').map(i=>data.genes[i].symbol),['E2F1','E2F2']);
const e2f=Object.keys(data.genes).find(i=>data.genes[i].symbol==='E2F1');
assert.equal(run('activitySign('+JSON.stringify(e2f)+')'),'Not evaluated');
dom['highlight-mr'].checked=false;dom['highlight-mr'].onchange();
assert.ok(!ring());
const fixture={schema:'repurposing/palbo-luma-mr/v1',cohort:'BRCA-LumA',network:'BRCA_LUMA',pert_id:'BRD-K51313569',
 model_id:'ACH-000019',dose_uM:0.5,hours:6,arm:'drug_viper_specific_v2_tf_cond',n_sig:1,generic_removed:true,
 scores:{E2F1:-1,E2F2:1,E2F4:0}};
const parse=v=>'parseActivity('+JSON.stringify(JSON.stringify(v))+')';
for(const bad of [{...fixture,hours:24},{...fixture,dose_uM:1},{...fixture,network:'BRCA'}, {...fixture,scores:{E2F1:null}}]){
 assert.throws(()=>run(parse(bad)));
}
run('labActivity='+parse(fixture));
dom['highlight-mr'].checked=true;dom['mr-opposed'].checked=true;
dom['mr-opposed'].onchange();
assert.equal(ring().attr['data-mr-members'],e2f);
assert.equal(run('activitySign('+JSON.stringify(e2f)+')'),'Opposed activity');
dom['mr-clear'].onclick();
assert.equal(run('activitySign('+JSON.stringify(e2f)+')'),'Not evaluated');
const result={map_sha256:sha256,disease_table:'results/step6/aracne_project_v2_tf/group_mr.tsv',
 cohort_regulators:rows.length,cohort_disease_mrs:154,mapped_regulators:Object.keys(expected).length,
 mapped_disease_mrs:Object.values(expected).filter(r=>r.q<.05).length,pathways:mapCounts,
 drug_activity_in_saved_map:'unavailable',opposition_test:'not estimated',import_verified_with_synthetic_scores:true};
fs.writeFileSync(output,JSON.stringify(result,null,2)+'\n');
console.log('Verified disease rows, grouped MR marks, missing drug state and exact-condition import.');
