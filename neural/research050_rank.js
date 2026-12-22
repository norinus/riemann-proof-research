function research050Rank(rows){
 const abs=x=>x<0n?-x:x;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function frac(s){const [a,b]=s.split("/").map(BigInt);if(b<=0n)throw Error("denominator");return [a,b]}
 const flo=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cei=(a,b)=>-flo(-a,b);
 const val=s=>{const [a,b]=frac(s);return Number(a)/Number(b)},group=r=>r.q.join(","),cert=r=>r.status==="certified_descent"&&val(r.drop)>0;
 const N=1024,scale=2n**40n;
 function screen(row){
  const q=row.q.map(frac);let L=1n;for(const [,b] of q)L=L/gcd(L,b)*b;
  const a=q.map(([x,b])=>x*(L/b));let norm=0n;
  if(a[0]!==0n||a[1]!==L||!Number.isSafeInteger(row.m)||row.m<=row.K||row.m<2)throw Error("invalid q or m");
  for(let k=1;k<a.length;k++){const b=BigInt(k);norm=norm*b+a[k]; // only used as scratch; exact normalization checked below
  }
  let Q=1n;for(let k=1;k<a.length;k++)Q=Q/gcd(Q,BigInt(k))*BigInt(k);
  if(a.slice(1).reduce((s,x,i)=>s+x*(Q/BigInt(i+1)),0n)!==0n)throw Error("normalization");
  const R=L+a.slice(2).reduce((s,x)=>s+abs(x),0n),m=row.m,M=BigInt(m);
  let lo=0n,hi=0n,u=0n,dp=0n;
  for(let n=1;n<=N;n++){let r=L;for(let k=1;k<a.length;k++)r-=a[k]*BigInt(Math.floor(n/k));const d=BigInt(n%(m+1)-n%m),w=BigInt(n)*BigInt(n+1),z=r*d*scale;lo+=flo(z,L*w);hi+=cei(z,L*w);dp+=flo(d*d*scale,w);u+=cei(d*d*scale,w);}
  const tail=cei(R*M*scale,L*BigInt(N+1)),dt=cei(M*M*scale,BigInt(N+1));lo-=tail;hi+=tail;u+=dt;
  const b=lo>0n?lo:hi<0n?hi:0n;
  const scoreNum=b*b,scoreDen=u*scale;
  return {lo,hi,u,scoreNum,scoreDen,features:[Math.log1p(row.K),Math.log1p(m-row.K),Math.log1p(m),Math.log1p(Number(R)/Number(L)),Math.log10(Math.max(1e-12,Math.abs(Number(lo+hi)/(2*Number(scale))))),Math.log10(Math.max(1e-12,Number(dp)/Number(scale)))]};
 }
 const rr=rows.map(r=>({...r,s:screen(r)}));
 const byScore=(a,b)=>{const d=b.s.scoreNum*a.s.scoreDen-a.s.scoreNum*b.s.scoreDen;return d>0n?1:d<0n?-1:a.m-b.m};
 const groups=[...new Set(rr.map(group))],folds=[];
 for(const hold of groups){
  const train=rr.filter(r=>group(r)!==hold&&cert(r)),test=rr.filter(r=>group(r)===hold);
  if(!train.length||train.some(r=>group(r)===hold))throw Error("leak");
  const xs=train.map(r=>r.s.features),mean=Array.from({length:6},(_,j)=>xs.reduce((s,x)=>s+x[j],0)/xs.length),sd=mean.map((v,j)=>Math.sqrt(xs.reduce((s,x)=>s+(x[j]-v)**2,0)/xs.length)||1);
  const x=r=>r.s.features.map((v,j)=>(v-mean[j])/sd[j]),target=r=>Math.log10(val(r.drop));
  let seed=50;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296};
  let W=Array.from({length:8},()=>Array.from({length:6},()=>.2*(rand()-.5))),b=Array(8).fill(0),v=Array.from({length:8},()=>.2*(rand()-.5)),c=0;
  function forward(x){const a=W.map((w,i)=>Math.tanh(w.reduce((s,t,j)=>s+t*x[j],b[i])));return {a,y:a.reduce((s,t,i)=>s+t*v[i],c)}}
  const loss=()=>train.reduce((s,r)=>s+(forward(x(r)).y-target(r))**2,0)/train.length;
  const initial=loss();for(let epoch=0;epoch<160;epoch++)for(const r of train){const z=x(r),{a,y}=forward(z),g=y-target(r),dv=v.slice();for(let i=0;i<8;i++){const d=g*dv[i]*(1-a[i]**2);for(let j=0;j<6;j++)W[i][j]-=.008*d*z[j];b[i]-=.008*d;v[i]-=.008*g*a[i]}c-=.008*g}
  const final=loss();if(!Number.isFinite(final))throw Error("loss");
  const cases=[];for(const name of [...new Set(test.map(r=>r.seed))]){
   const g=test.filter(r=>r.seed===name),pick=rs=>rs.slice(0,3).find(cert),baseline=pick(g.slice().sort((a,b)=>a.m-b.m)),coarse=pick(g.slice().sort(byScore)),mlp=pick(g.slice().sort((a,b)=>forward(x(b)).y-forward(x(a)).y)),oracle=g.filter(cert).sort((a,b)=>val(b.drop)-val(a.drop))[0];
   const res=r=>({m:r?.m??null,drop:r?val(r.drop):0});
   cases.push({name,baseline:res(baseline),coarse:res(coarse),mlp:res(mlp),oracle:res(oracle)});
  }folds.push({hold,train:train.length,test:test.length,initial,final,cases});
 }
 const cases=folds.flatMap(f=>f.cases),stats=k=>({wins:cases.filter(c=>c[k].drop>c.baseline.drop).length,ties:cases.filter(c=>c[k].drop===c.baseline.drop).length,losses:cases.filter(c=>c[k].drop<c.baseline.drop).length});
 // Every coarse positive certificate on a row with a stored fine certificate must fit the fine bound on B and overlap its D upper interval. Fine upper is not a lower, so no monotonicity assumption.
 let overlap=0;for(const r of rr){const [l,ld]=frac(r.B_lo),[h,hd]=frac(r.B_hi);if(r.s.lo*hd>h*scale||r.s.hi*ld<l*scale)throw Error("disjoint B intervals");overlap++}
 return {N,scale:scale.toString(),rows:rr.length,coarseCertified:rr.filter(r=>r.s.scoreNum>0n).length,overlap,epochsPerFold:160,folds,coarse:stats("coarse"),mlp:stats("mlp"),note:"Stored fine labels are retrospective evaluation only; all rows screened, not compute-budget matched."};
}
if(typeof module!=='undefined'){module.exports=research050Rank;if(require.main===module)console.log(JSON.stringify(research050Rank(require('../data/research048-dependencies.json').training_examples),null,2));}
