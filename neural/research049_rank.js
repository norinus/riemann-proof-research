function research049Rank(rows){
 const value=s=>{const [a,b]=s.split("/").map(Number);return a/b}, key=r=>r.q.join(",");
 const groups=[...new Set(rows.map(key))],cert=r=>r.status==="certified_descent"&&value(r.drop)>0;
 const features=r=>[Math.log1p(r.K),Math.log1p(r.m-r.K),Math.log1p(r.m),Math.log1p(r.q.length-1),Math.log1p(r.q.reduce((a,s)=>a+Math.abs(value(s)),0)),r.q.reduce((a,s)=>a+value(s),0)];
 const out=[];
 for(const hold of groups){
  const train=rows.filter(r=>key(r)!==hold&&cert(r)),test=rows.filter(r=>key(r)===hold);
  if(train.some(r=>key(r)===hold)||!train.length)throw Error("split");
  const xs=train.map(features),mean=Array.from({length:6},(_,j)=>xs.reduce((s,x)=>s+x[j],0)/xs.length),sd=mean.map((v,j)=>Math.sqrt(xs.reduce((s,x)=>s+(x[j]-v)**2,0)/xs.length)||1);
  const norm=r=>features(r).map((v,j)=>(v-mean[j])/sd[j]),target=r=>Math.log10(value(r.drop));
  let seed=48;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296};
  let W=Array.from({length:8},()=>Array.from({length:6},()=>.2*(rand()-.5))),b=Array(8).fill(0),v=Array.from({length:8},()=>.2*(rand()-.5)),c=0;
  function forward(x){const a=W.map((w,i)=>Math.tanh(w.reduce((s,t,j)=>s+t*x[j],b[i])));return {a,y:a.reduce((s,t,i)=>s+t*v[i],c)}}
  const loss=()=>train.reduce((s,r)=>s+(forward(norm(r)).y-target(r))**2,0)/train.length;
  const initial=loss();
  for(let epoch=0;epoch<160;epoch++)for(const r of train){const x=norm(r),{a,y}=forward(x),g=y-target(r),dv=v.slice();for(let i=0;i<8;i++){const d=g*dv[i]*(1-a[i]**2);for(let j=0;j<6;j++)W[i][j]-=.008*d*x[j];b[i]-=.008*d;v[i]-=.008*g*a[i]}c-=.008*g}
  const final=loss();if(!Number.isFinite(final))throw Error("nonfinite");
  const cases=[];
  for(const name of [...new Set(test.map(r=>r.seed))]){
   const group=test.filter(r=>r.seed===name),ranking=group.map(r=>({r,score:forward(norm(r)).y})).sort((a,b)=>b.score-a.score).map(x=>x.r);
   const asc=group.slice().sort((a,b)=>a.m-b.m),oracle=group.filter(cert).sort((a,b)=>value(b.drop)-value(a.drop))[0];
   // Stored labels are evaluation only, not authentic certificates for live updates.
   const pick=xs=>xs.slice(0,3).find(cert),a=pick(ranking),z=pick(asc);
   cases.push({name,mlp:a?.m??null,baseline:z?.m??null,oracle:oracle?.m??null,mlpDrop:a?value(a.drop):0,baselineDrop:z?value(z.drop):0,oracleDrop:oracle?value(oracle.drop):0});
  }
  out.push({hold,train:train.length,test:test.length,initial,final,cases});
 }
 const cases=out.flatMap(x=>x.cases);return {folds:out,epochsPerFold:160,cases:cases.length,wins:cases.filter(c=>c.mlpDrop>c.baselineDrop).length,ties:cases.filter(c=>c.mlpDrop===c.baselineDrop).length,losses:cases.filter(c=>c.mlpDrop<c.baselineDrop).length,heuristicOnly:true};
}
if(typeof module!=='undefined'){module.exports=research049Rank;if(require.main===module)console.log(JSON.stringify(research049Rank(require('../data/research048-dependencies.json').training_examples),null,2));}
