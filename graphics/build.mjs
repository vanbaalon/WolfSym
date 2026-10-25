import { build } from 'esbuild';
import { mkdir, copyFile, readFile, writeFile } from 'node:fs/promises';
await mkdir('../python/wolfsymb/viz/_assets', {recursive:true});
const common = {bundle:true, minify:true, legalComments:'eof', target:'es2020'};
const worker = await build({...common,entryPoints:['src/render-worker.ts'],platform:'browser',format:'iife',write:false});
await build({...common, define:{__WOLFVIZ_WORKER_SOURCE__:JSON.stringify(worker.outputFiles[0].text)}, entryPoints:['src/browser.ts'], outfile:'../python/wolfsymb/viz/_assets/wolfviz.js', platform:'browser', format:'iife'});
await build({...common, entryPoints:['src/export.ts'], outfile:'../python/wolfsymb/viz/_assets/export.cjs', platform:'node', format:'cjs'});
await build({bundle:true, entryPoints:['tests/engine.test.ts'], outfile:'build/engine.test.cjs', platform:'node', format:'cjs'});
await build({bundle:true, entryPoints:['src/engine.ts'], outfile:'build/engine.cjs', platform:'node', format:'cjs'});
await build({bundle:true, entryPoints:['src/numeric.ts'], outfile:'build/numeric.cjs',platform:'node',format:'cjs'});
await build({bundle:true, entryPoints:['src/scientific.ts'], outfile:'build/scientific.cjs',platform:'node',format:'cjs'});
await copyFile('node_modules/three/LICENSE','../python/wolfsymb/viz/_assets/THREE-LICENSE');
await copyFile('node_modules/@xmldom/xmldom/LICENSE','../python/wolfsymb/viz/_assets/XMLDOM-LICENSE');
await copyFile('node_modules/mathjax-full/LICENSE','../python/wolfsymb/viz/_assets/MATHJAX-LICENSE');



const lock=JSON.parse(await readFile('package-lock.json','utf8'));
const inventory={format:'wolfviz.dependency-inventory/1',runtime:['mathjax-full@3.2.2','three@0.186.1','@xmldom/xmldom@0.9.12'],packages:Object.entries(lock.packages).filter(([path])=>path).map(([path,p])=>({path,version:p.version,license:p.license,integrity:p.integrity,dev:!!p.dev,optional:!!p.optional}))};
await writeFile('dependencies.json',JSON.stringify(inventory,null,2)+'\n');
await copyFile('../mathematica/WolfViz.wl','../python/wolfsymb/viz/_assets/WolfViz.wl');
