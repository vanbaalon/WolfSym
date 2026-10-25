import {sha256} from './packed';
/** Hash actual portable JSON/SVG bytes, including the current view. No clock data. */
export function exportManifest(spec:unknown,svg:string,names:[string,string]=['wolfsymb-figure.json','wolfsymb-figure.svg']){
 const bytes=(s:string)=>new TextEncoder().encode(s),json=JSON.stringify(spec,null,2);
 let metadata:unknown=null;
 if(typeof DOMParser!=='undefined'){
   try{const text=new DOMParser().parseFromString(svg,'image/svg+xml').querySelector('metadata')?.textContent;if(text)metadata=JSON.parse(text);}catch{}
 }
 return {format:'wolfviz.browser-export/1',files:{[names[0]]:{sha256:sha256(bytes(json)),bytes:bytes(json).length},[names[1]]:{sha256:sha256(bytes(svg)),bytes:bytes(svg).length}},metadata,
 trust:'Hashes detect file changes, not authorship or mathematical validity.',representation:'current projected-vector SVG; embedded rasters listed in metadata'};
}
