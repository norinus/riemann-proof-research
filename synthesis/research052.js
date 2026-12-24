function research052(){
 const ck=(v,m)=>{if(!v)throw Error(m)};
 function primes(R){ck(Number.isSafeInteger(R)&&R>=2&&R<=200000,"R range");const a=new Uint8Array(R+1);a.fill(1,2);for(let p=2;p*p<=R;p++)if(a[p])for(let n=p*p;n<=R;n+=p)a[n]=0;return Array.from({length:R-1},(_,i)=>i+2).filter(p=>a[p]);}
 function root(p){const n=BigInt(p)**3n;let lo=0n,hi=BigInt(p);while(hi-lo>1n){const mid=(lo+hi)/2n;if(mid**4n>=n)hi=mid;else lo=mid;}ck((hi-1n)**4n<n&&hi**4n>=n,"root");return hi;}
 function upper(R){let u=1n,v=1n;const ps=primes(R);for(const p of ps){const k=root(p);u*=k-1n;v*=k;}return {u,v,count:ps.length};}
 function certificate(b,L,R){ck(Number.isSafeInteger(b)&&b>=1&&b<=100000&&Number.isSafeInteger(L)&&L>=2&&L<=100000,"b,L range");const l=BigInt(L),bb=BigInt(b);ck(Number.isSafeInteger(R)&&R>=2&&BigInt(R)<=l**4n,"R <= L^4");const den=l**3n,num=den-(11n*bb+9n)*l*l-18n*(bb+1n)*l-1n;const {u,v,count}=upper(R);const floor=num>0n?num*v/(6n*den*u):0n;return {b,L,R,Y:(l**4n).toString(),primeCount:count,positive:num>0n,lowerFloor:floor.toString()};}
 function audit(g){const map=new Map(g.map(x=>[x.id,x]));ck(map.size===g.length,"duplicate");const visiting=new Set(),done=new Set();function go(k){ck(map.has(k)&&!visiting.has(k),"missing or cycle");if(done.has(k))return;visiting.add(k);for(const d of map.get(k).depends)go(d);visiting.delete(k);done.add(k);}for(const k of map.keys())go(k);return {nodes:done.size,edges:g.reduce((a,x)=>a+x.depends.length,0)};}
 function selfTest(){let roots=0,monotone=0,rejections=0;for(const p of primes(200000)){root(p);roots++;}let prev=upper(2);for(const R of [10,100,1000,10000,32768,65536,100000,200000]){const cur=upper(R);ck(cur.u*prev.v<prev.u*cur.v,"monotone");prev=cur;monotone++;}
 const cases=[[1,32,32768],[1,64,65536],[1,64,100000],[1,64,200000],[2,64,200000],[1,2,2]].map(a=>certificate(...a));
 ck(BigInt(cases[0].lowerFloor)>1n&&BigInt(cases[3].lowerFloor)>BigInt(cases[2].lowerFloor)&&!cases[5].positive,"case checks");
 for(const f of [()=>certificate(0,32,10),()=>certificate(1,2,17),()=>certificate(1,32,200001),()=>audit([{id:"x",depends:["x"]}]),()=>audit([{id:"x",depends:["y"]}]),()=>audit([{id:"x",depends:[]},{id:"x",depends:[]}])]){try{f();}catch(e){rejections++;continue;}throw Error("accepted invalid");}
 return {roots,monotone,caseAssertions:3,rejections,cases};}
 return {certificate,audit,selfTest};
}
if(typeof module!=='undefined'){module.exports=research052();if(require.main===module)console.log(JSON.stringify(module.exports.selfTest(),null,2));}
