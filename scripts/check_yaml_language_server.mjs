import fs from 'node:fs';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
import path from 'node:path';
// Dev-only integration: node scripts/check_yaml_language_server.mjs SCHEMA NODE_MODULES
const [schemaPath, modules] = process.argv.slice(2);
if (!schemaPath || !modules) throw Error('Expected schema JSON path and node_modules directory');
const require=createRequire(pathToFileURL(path.resolve(modules, '../package.json')));
const {getLanguageService}=await import(pathToFileURL(path.resolve(modules, 'yaml-language-server/out/src/languageservice/yamlLanguageService.js')));
const {TextDocument}=require('vscode-languageserver-textdocument');
const schema=JSON.parse(fs.readFileSync(schemaPath,'utf8'));
const service=getLanguageService({schemaRequestService:async()=>JSON.stringify(schema),workspaceContext:{resolveRelativePath:(p,r)=>new URL(p,r).toString()}});
service.configure({validate:true,completion:true,hover:true,schemas:[{uri:'file:///tmp/mdscope334.schema.json',fileMatch:['*.yaml'],schema}]});
let version=0;
const header='systems:\n  sample:\n    topology: top.pdb\n    replicates: [run.xtc]\n';
for(const text of [header+'analyses: {shared_states: {n_states: 0}}\n', header+'statistics: {block: {tau_multiplier: 0}}\n', header+'statistics: {hypothesis_tests: {permutation_draws: 0}}\n', header+'statistics: {residue_response: {min_length: 1}}\n', header+'trajectory:\n  stride: 0\n',header+'analyses:\n  density_1d:\n    runs:\n      test:\n        axiz: q\n', header+'analyses:\n  sasa: {enabled: true, n_points: 0}\n', header+'statistics:\n  metric_selection:\n    profiles: [{profile: rmsf, inference: yes-string}]\n', header+'analyses:\n  density_1d:\n    selections:\n      x: {selection: all, mode: bogus}\n']) {
 const doc=TextDocument.create('file:///tmp/authoring.yaml','yaml',++version,text);
 const diagnostics = await service.doValidation(doc,false);
 console.log('DIAGNOSTICS', diagnostics.map(d=>d.message));
 if (!diagnostics.length) throw Error('Missing invalid-value diagnostic');
}
for(const [tail,expected] of [['analyses:\n  density_1d:\n    ', 'axis'], ['analyses:\n  density_1d:\n    axis: ', 'z'],['analyses:\n  density_1d:\n    runs:\n      custom:\n        ', 'axis'],['plots:\n  include:\n    - ', 'bilayer_normal']]) {
 const doc=TextDocument.create('file:///tmp/authoring.yaml','yaml',++version,header+tail);
 const result=await service.doComplete(doc,doc.positionAt(doc.getText().length),false);
 console.log('COMPLETE',expected,result.items.slice(0,7).map(i=>i.label),result.items.length);
 if (!result.items.some(i=>i.label.replaceAll('"','').includes(expected))) throw Error('Missing completion '+expected);
}

for(const tail of ['statistics: {metric_selection: null, block: null, bootstrap_draws: 100.0}\n', 'selections: {groups: null}\n', 'analyses: {sasa: {enabled: true, algorithm: sR}, lipid_enrichment: {shell_edges_A: [0, 2.5, 5]}}\n']) {
 const doc=TextDocument.create('file:///tmp/authoring.yaml','yaml',++version,header+tail);
 const diagnostics=await service.doValidation(doc,false);
 if(diagnostics.length) throw Error('Supported backend form rejected: '+JSON.stringify(diagnostics));
}
console.log('Supported null, numeric and normalized backend forms PASS');
