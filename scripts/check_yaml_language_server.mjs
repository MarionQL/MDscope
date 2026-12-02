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
for(const text of [header+'trajectory:\n  stride: 0\n',header+'analyses:\n  density_1d:\n    runs:\n      test:\n        axiz: q\n']) {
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
