/** Offline finite float64 buffers; decoded cache <= 8 MiB, <= 4 entries. */
export type Packed = {version:1;encoding:'base64-f64le';kind:'xy'|'grid';shape:[number,number];bytes:number;sha256:string;data:string};
const cache=new Map<string,{data:Float64Array;encoded:string}>();let bytes=0;
export function specBudget(s:any){const leaves=s?.schema==='wolfsymb.visual/3'?s.panels?.map((p:any)=>p.figure)??[]:[s];return leaves.some((f:any)=>f?.plots?.some((p:any)=>p?.packed))?12*1024*1024:1e6;}
// SHA-256 over raw bytes; synchronous so browser and Node validation are identical.
export function sha256(b:Uint8Array):string{
 const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 const size=Math.ceil((b.length+9)/64)*64,v=new Uint8Array(size);v.set(b);v[b.length]=128;const dv=new DataView(v.buffer);dv.setUint32(size-4,b.length*8);dv.setUint32(size-8,Math.floor(b.length/0x20000000));
 const h=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19],w=new Uint32Array(64),r=(x:number,n:number)=>(x>>>n)|(x<<(32-n));
 for(let off=0;off<size;off+=64){for(let i=0;i<16;i++)w[i]=dv.getUint32(off+i*4);for(let i=16;i<64;i++)w[i]=(w[i-16]+(r(w[i-15],7)^r(w[i-15],18)^(w[i-15]>>>3))+w[i-7]+(r(w[i-2],17)^r(w[i-2],19)^(w[i-2]>>>10)))>>>0;
 let [a,b,c,d,e,f,g,z]=h;for(let i=0;i<64;i++){const t1=(z+(r(e,6)^r(e,11)^r(e,25))+((e&f)^(~e&g))+K[i]+w[i])>>>0,t2=((r(a,2)^r(a,13)^r(a,22))+((a&b)^(a&c)^(b&c)))>>>0;z=g;g=f;f=e;e=(d+t1)>>>0;d=c;c=b;b=a;a=(t1+t2)>>>0;}[a,b,c,d,e,f,g,z].forEach((n,i)=>h[i]=(h[i]+n)>>>0);}
 return h.map(n=>n.toString(16).padStart(8,'0')).join('');
}
export function decodePacked(p:Packed):Float64Array{
 const cached=cache.get(p.sha256);if(cached&&cached.encoded===p.data){cache.delete(p.sha256);cache.set(p.sha256,cached);return cached.data;}
 const raw=Uint8Array.from(atob(p.data),c=>c.charCodeAt(0));if(raw.length!==p.bytes||sha256(raw)!==p.sha256)throw Error('Packed buffer checksum mismatch');
 const dv=new DataView(raw.buffer),data=new Float64Array(raw.length/8);for(let i=0;i<data.length;i++){data[i]=dv.getFloat64(i*8,true);if(!Number.isFinite(data[i])||Math.abs(data[i])>1e100)throw Error('Nonfinite packed value');}
 while(cache.size&&(cache.size>=4||bytes+data.byteLength>8*1024*1024)){const [k,v]=cache.entries().next().value!;cache.delete(k);bytes-=v.data.byteLength;}
 cache.set(p.sha256,{data,encoded:p.data});bytes+=data.byteLength;return data;
}
export function validatePacked(plot:any):number{
 const p=plot.packed,fail=()=>{throw Error('Malformed packed data');};
 if(!p||p.version!==1||p.encoding!=='base64-f64le'||!['xy','grid'].includes(p.kind)||!Array.isArray(p.shape)||p.shape.length!==2||!p.shape.every((n:any)=>Number.isInteger(n)&&n>0))fail();
 const [n,m]=p.shape,size=n*m*8;
 if(size>8*1024*1024||p.bytes!==size||typeof p.sha256!=='string'||!/^[0-9a-f]{64}$/.test(p.sha256)||typeof p.data!=='string'||p.data.length!==4*Math.ceil(size/3)||!/^[A-Za-z0-9+/]*={0,2}$/.test(p.data))fail();
 if(p.kind==='xy'){if(n>200000||m!==2||plot.kind!=='series'||!['line','scatter'].includes(plot.mode)||plot.data?.length||plot.ids?.length||Object.keys(plot.errors??{}).length)fail();}
 else if(Math.max(n,m)>1024||plot.kind!=='field'||plot.mode!=='density'||plot.program)fail();
 const v=decodePacked(p);if(p.kind==='xy'&&plot.mode==='line')for(let i=2;i<v.length;i+=2)if(v[i]<v[i-2])fail();return size;
}
export function packedMetrics(){return {entries:cache.size,decoded_bytes:bytes,byte_budget:8*1024*1024};}
export function packedSummary(p:any){if(!p?.packed)return p;const {data,...buffer}=p.packed;return {...p,packed:buffer,source_payload:'retained in portable HTML/JSON'};}

type XYView={rows:number[][];indices:number[];aggregated:boolean;visible:number;bins:{x:number;y:number;count:number;xmin:number;xmax:number;ymin:number;ymax:number}[]};
export function xyView(p:Packed,mode:string,domain:[number,number],yrange:[number,number],width:number,height:number,X:(x:number)=>number,Y:(y:number)=>number):XYView{
 const v=decodePacked(p),visible:number[]=[],n=p.shape[0];let start=0,end=n;
 if(mode==='line'){const bound=(x:number)=>{let a=0,b=n;while(a<b){const m=(a+b)>>>1;if(v[m*2]<x)a=m+1;else b=m;}return a;};start=Math.max(0,bound(domain[0])-1);end=Math.min(n,bound(domain[1])+1);}
 for(let i=start;i<end;i++)if(mode==='line'||v[i*2]>=domain[0]&&v[i*2]<=domain[1]&&v[i*2+1]>=yrange[0]&&v[i*2+1]<=yrange[1])visible.push(i);
 if(visible.length<=2000)return {rows:visible.map(i=>[v[i*2],v[i*2+1]]),indices:visible,aggregated:false,visible:visible.length,bins:[]};
 if(mode==='line'){
 const bins=new Map<number,number[]>();for(const i of visible){const key=Math.max(0,Math.min(Math.ceil(width),Math.floor(X(v[i*2])-X(domain[0]))));const b=bins.get(key);if(!b)bins.set(key,[i,i,i,i]);else{b[3]=i;if(v[i*2+1]<v[b[1]*2+1])b[1]=i;if(v[i*2+1]>v[b[2]*2+1])b[2]=i;}}
 const indices=[...new Set([...bins.values()].flatMap(b=>[...new Set(b)].sort((a,b)=>a-b)))];return {rows:indices.map(i=>[v[i*2],v[i*2+1]]),indices,aggregated:true,visible:visible.length,bins:[]};
 }
 const cell=Math.max(8,Math.ceil(Math.sqrt(width*height/2500))),bins=new Map<string,{x:number;y:number;count:number;xmin:number;xmax:number;ymin:number;ymax:number}>();
 for(const i of visible){const x=v[i*2],y=v[i*2+1],key=Math.floor((X(x)-X(domain[0]))/cell)+','+Math.floor((Y(y)-Y(yrange[1]))/cell),b=bins.get(key);if(b){b.count++;b.x+=(x-b.x)/b.count;b.y+=(y-b.y)/b.count;b.xmin=Math.min(b.xmin,x);b.xmax=Math.max(b.xmax,x);b.ymin=Math.min(b.ymin,y);b.ymax=Math.max(b.ymax,y);}else bins.set(key,{x,y,count:1,xmin:x,xmax:x,ymin:y,ymax:y});}
 return {rows:[],indices:[],aggregated:true,visible:visible.length,bins:[...bins.values()]};
}

/** Visible grid tiles: bounded 64x64 cell means, full source ranges in diagnostics. */
export function gridView(p:Packed,bounds:number[],domain:[number,number],yrange:[number,number]){
 const v=decodePacked(p),[ny,nx]=p.shape,[a,b,c,d]=bounds;
 const clamp=(n:number,max:number)=>Math.max(0,Math.min(max,n));
 const x0=clamp(Math.floor((domain[0]-a)/(b-a)*nx),nx),x1=clamp(Math.ceil((domain[1]-a)/(b-a)*nx),nx),y0=clamp(Math.floor((yrange[0]-c)/(d-c)*ny),ny),y1=clamp(Math.ceil((yrange[1]-c)/(d-c)*ny),ny);
 const sx=Math.max(1,Math.ceil((x1-x0)/64)),sy=Math.max(1,Math.ceil((y1-y0)/64)),grid:number[][]=[],counts:number[][]=[],ranges:number[][][]=[];
 for(let j=y0;j<y1;j+=sy){const row:number[]=[],count:number[]=[],range:number[][]=[];for(let i=x0;i<x1;i+=sx){let mean=0,n=0,lo=Infinity,hi=-Infinity;for(let y=j;y<Math.min(y1,j+sy);y++)for(let x=i;x<Math.min(x1,i+sx);x++){const z=v[y*nx+x];n++;mean+=(z-mean)/n;lo=Math.min(lo,z);hi=Math.max(hi,z);}row.push(mean);count.push(n);range.push([lo,hi]);}grid.push(row);counts.push(count);ranges.push(range);}
 const ax=Array.from({length:(grid[0]?.length??0)+1},(_,i)=>a+Math.min(x1,x0+i*sx)/nx*(b-a)),ay=Array.from({length:grid.length+1},(_,i)=>c+Math.min(y1,y0+i*sy)/ny*(d-c));
 return {grid,counts,ranges,axes:[ax,ay] as [number[],number[]],domain:[ax[0],ax.at(-1),ay[0],ay.at(-1)] as number[],aggregated:sx>1||sy>1,source_window:[x0,x1,y0,y1]};
}
