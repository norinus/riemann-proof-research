function research048Rank(rows){
 const value=s=>{const [a,b]=s.split("/").map(Number);return a/b};
 const key=r=>r.q.join(",");
 const hold=rows.find(r=>r.seed==="zero_mean").q.join(",");
 const train=rows.filter(r=>key(r)!==hold&&r.status==="certified_descent"),test=rows.filter(r=>key(r)===hold);
 const features=r=>[Math.log1p(r.K),Math.log1p(r.m-r.K),Math.log1p(r.m),Math.log1p(r.q.length-1),Math.log1p(r.q.reduce((a,s)=>a+Math.abs(value(s)),0)),r.q.reduce((a,s)=>a+value(s),0)];
 const n=6,h=8;let seed=48;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296};
 const xs=train.map(features),mean=Array.from({length:n},(_,j)=>xs.reduce((s,x)=>s+x[j],0)/xs.length),sd=mean.map((v,j)=>Math.sqrt(xs.reduce((s,x)=>s+(x[j]-v)**2,0)/xs.length)||1);
 const norm=r=>features(r).map((v,j)=>(v-mean[j])/sd[j]),target=r=>Math.log10(value(r.drop));
 let W=Array.from({length:h},()=>Array.from({length:n},()=>0.2*(rand()-.5))),b=Array(h).fill(0),v=Array.from({length:h},()=>0.2*(rand()-.5)),c=0;
 function forward(x){let a=W.map((w,i)=>Math.tanh(w.reduce((s,t,j)=>s+t*x[j],b[i])));return {a,y:a.reduce((s,t,i)=>s+t*v[i],c)}}
 const loss=()=>train.reduce((s,r)=>s+(forward(norm(r)).y-target(r))**2,0)/train.length;
 const initial=loss(),lr=.008;
 for(let epoch=0;epoch<160;epoch++)for(const r of train){let x=norm(r),{a,y}=forward(x),g=y-target(r);let dv=v.slice();for(let i=0;i<h;i++){let d=g*dv[i]*(1-a[i]**2);for(let j=0;j<n;j++)W[i][j]-=lr*d*x[j];b[i]-=lr*d;v[i]-=lr*g*a[i]}c-=lr*g}
 const final=loss();if(!Number.isFinite(final)||final>=initial)throw Error("training smoke test");
 let groups=[];for(const seed of [...new Set(test.map(r=>r.seed))]){
  const group=test.filter(r=>r.seed===seed),ranked=group.map(r=>({r,score:forward(norm(r)).y})).sort((a,b)=>b.score-a.score);
  if(ranked.some(x=>!Number.isFinite(x.score)))throw Error("nonfinite score");
  const gate=items=>items.map(x=>x.r).find(r=>{if(r.status!=="certified_descent")return false;const [a,b]=r.drop.split("/").map(BigInt);return a>0n&&b>0n})??null;
  const selected=gate(ranked.slice(0,3)),baseline=gate(group.slice(0,3).map(r=>({r})));
  if(gate([{r:{status:"inconclusive",drop:"0/1"}}])!==null)throw Error("gate");
  groups.push({seed,ranked:ranked.map(x=>x.r.m),selected:selected?.m??null,selected_drop:selected?value(selected.drop):null,baseline:baseline?.m??null,baseline_drop:baseline?value(baseline.drop):null});
 }
 return {train:train.length,test:test.length,holdoutGroups:groups,loss_initial:initial,loss_final:final,epochs:160,heuristic_only:true,model:{W,b,v,c,mean,sd},note:"Training on certified lower bounds only; inconclusive excluded from training. Held-out split by exact q. Gate reads stored certificates; fresh exact certification required before applying any update."};
}
if(typeof module!=='undefined'){module.exports=research048Rank;if(require.main===module){const data=require('../data/research048-dependencies.json');console.log(JSON.stringify(research048Rank(data.training_examples),null,2));}}
