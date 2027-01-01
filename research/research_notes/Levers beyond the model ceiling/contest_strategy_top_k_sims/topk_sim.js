// Chance of a top-k finish in a contest decided mostly by noise.
// Run: node topk_sim.js > topk_sim_log.txt      (no packages needed)
//
// Model. Private score of a team = shared part + own part. The shared part moves every honest team
// together, so it cancels in the ranking. Only the own (idiosyncratic) part is simulated.
// Unit: s = idiosyncratic SD of one ordinary honest model (about 0.006 of score if two honest models
// have a rank correlation of 0.9; see the note for the conversion).
//   rivals: groups {n, mu, sd}  -> n teams, own part ~ Normal(mu, sd)
//   us:     picks  {d, m}       -> own part ~ Normal(d, m); r = correlation between our two picks;
//                                  the better pick counts.
// For our score x, the number of rivals above x is close to Poisson with mean
// Lambda(x) = sum over groups of n * (1 - Phi((x - mu) / sd)), so P(top k | x) = PoissonCDF(k-1, Lambda(x)).
'use strict';
let seed = 2027;
function rnd(){ seed |= 0; seed = seed + 0x6D2B79F5 | 0; let t = Math.imul(seed ^ seed >>> 15, 1 | seed); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }
function gauss(){ let u=0,v=0; while(u===0)u=rnd(); v=rnd(); return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*v); }
function Phi(x){ const z=Math.abs(x)/Math.SQRT2; const t=1/(1+0.5*z);
  const y=t*Math.exp(-z*z-1.26551223+t*(1.00002368+t*(0.37409196+t*(0.09678418+t*(-0.18628806+t*(0.27886807+t*(-1.13520398+t*(1.48851587+t*(-0.82215223+t*0.17087277)))))))));
  return x>=0?1-0.5*y:0.5*y; }
function qnorm(p){ let lo=-10,hi=10; for(let i=0;i<80;i++){const m=(lo+hi)/2; if(Phi(m)<p)lo=m; else hi=m;} return (lo+hi)/2; }
function poisCDF(k,lam){ if(lam<=0) return 1; if(lam>500) return Phi((k+0.5-lam)/Math.sqrt(lam));
  let logTerm=-lam, sum=0; for(let i=0;i<=k;i++){ if(i>0) logTerm+=Math.log(lam/i); sum+=Math.exp(logTerm);} return Math.min(1,sum); }
function Lambda(x,groups){ let L=0; for(const g of groups) L+=g.n*(1-Phi((x-g.mu)/g.sd)); return L; }
function pTop(groups,k,picks,r,nDraw=200000){ let acc=0;
  for(let i=0;i<nDraw;i++){ const z1=gauss(); let x=picks[0].d+picks[0].m*z1;
    if(picks.length>1){ const z2=r*z1+Math.sqrt(1-r*r)*gauss(); const x2=picks[1].d+picks[1].m*z2; if(x2>x)x=x2; }
    acc+=poisCDF(k-1,Lambda(x,groups)); } return acc/nDraw; }
const pc=p=>(100*p).toFixed(p<0.01?2:1)+'%';
const K=10;

console.log('=== T1. One pick. Rivals: N equal teams with own SD 1. Us: edge d, SD multiplier m. P(top 10) ===');
for(const N of [1000,2000,5300]){
  const groups=[{n:N,mu:0,sd:1}]; const t=qnorm(1-K/N);
  console.log(`N=${N}  cut-off = ${t.toFixed(2)} s above the field`);
  console.log('edge d \\ m      1       1.5      2       3     | normal shortcut 1-Phi((t-d)/m) for m=1 and m=2');
  for(const d of [-2,-1,-0.5,0,0.5,1,2,3]){
    let row=`d=${String(d).padStart(5)}     `;
    for(const m of [1,1.5,2,3]) row+=pc(pTop(groups,K,[{d,m}],0)).padStart(8);
    row+='   | '+pc(1-Phi((t-d)/1))+' '+pc(1-Phi((t-d)/2)); console.log(row);
  }
}

console.log('\n=== T2. Two picks, the better one counts. N=2000 equal rivals. P(top 10) ===');
{ const groups=[{n:2000,mu:0,sd:1}];
  const cases=[
    ['two near-copies, ordinary (d=0,m=1), r=0.99',[{d:0,m:1},{d:0,m:1}],0.99],
    ['two ordinary, r=0.9',[{d:0,m:1},{d:0,m:1}],0.9],
    ['two bold (d=0,m=2), r=0.99',[{d:0,m:2},{d:0,m:2}],0.99],
    ['two bold (d=0,m=2), r=0.9',[{d:0,m:2},{d:0,m:2}],0.9],
    ['two bold (d=0,m=2), r=0.5',[{d:0,m:2},{d:0,m:2}],0.5],
    ['two bold (d=0,m=2), r=0',[{d:0,m:2},{d:0,m:2}],0],
    ['two bold (d=0,m=2), r=-0.5',[{d:0,m:2},{d:0,m:2}],-0.5],
    ['two bold (d=0,m=2), r=-0.9',[{d:0,m:2},{d:0,m:2}],-0.9],
    ['ordinary (d=0,m=1) + bold (d=0,m=2), r=0',[{d:0,m:1},{d:0,m:2}],0],
    ['ordinary (d=0,m=1) + bold with cost (d=-1,m=2), r=0',[{d:0,m:1},{d:-1,m:2}],0],
    ['two bold with cost (d=-1,m=2), r=0',[{d:-1,m:2},{d:-1,m:2}],0],
    ['two bold with cost (d=-1,m=2), r=0.5',[{d:-1,m:2},{d:-1,m:2}],0.5],
    ['two very bold with cost (d=-2,m=3), r=0',[{d:-2,m:3},{d:-2,m:3}],0],
    ['two half-bold (d=0,m=1.5), r=0',[{d:0,m:1.5},{d:0,m:1.5}],0],
    ['two half-bold (d=0,m=1.5), r=0.5',[{d:0,m:1.5},{d:0,m:1.5}],0.5],
    ['two half-bold with cost (d=-0.5,m=1.5), r=0',[{d:-0.5,m:1.5},{d:-0.5,m:1.5}],0],
    ['two half-bold with cost (d=-1,m=1.5), r=0',[{d:-1,m:1.5},{d:-1,m:1.5}],0],
    ['edge +0.5: near-copies (d=0.5,m=1), r=0.99',[{d:0.5,m:1},{d:0.5,m:1}],0.99],
    ['edge +0.5: two half-bold (d=0.5,m=1.5), r=0.3',[{d:0.5,m:1.5},{d:0.5,m:1.5}],0.3],
    ['edge +0.5: two bold (d=0.5,m=2), r=0',[{d:0.5,m:2},{d:0.5,m:2}],0],
    ['edge +1: near-copies (d=1,m=1), r=0.99',[{d:1,m:1},{d:1,m:1}],0.99],
    ['edge +1: two bold (d=1,m=2), r=0',[{d:1,m:2},{d:1,m:2}],0],
    ['edge +2: near-copies (d=2,m=1), r=0.99',[{d:2,m:1},{d:2,m:1}],0.99],
    ['edge +2: two ordinary (d=2,m=1), r=0',[{d:2,m:1},{d:2,m:1}],0],
    ['edge +2: two bold (d=2,m=2), r=0',[{d:2,m:2},{d:2,m:2}],0],
    ['edge +3: near-copies (d=3,m=1), r=0.99',[{d:3,m:1},{d:3,m:1}],0.99],
    ['edge +3: two ordinary (d=3,m=1), r=0.5',[{d:3,m:1},{d:3,m:1}],0.5],
    ['edge +3: two ordinary (d=3,m=1), r=0',[{d:3,m:1},{d:3,m:1}],0],
    ['edge +3: two bold (d=3,m=2), r=0',[{d:3,m:2},{d:3,m:2}],0],
    ['edge +4: near-copies (d=4,m=1), r=0.99',[{d:4,m:1},{d:4,m:1}],0.99],
    ['edge +4: two bold (d=4,m=2), r=0',[{d:4,m:2},{d:4,m:2}],0],
    ['edge +4: two cautious (d=4,m=0.7), r=0.9',[{d:4,m:0.7},{d:4,m:0.7}],0.9],
  ];
  for(const [name,picks,r] of cases) console.log(pc(pTop(groups,K,picks,r)).padStart(8)+'  '+name);
}

console.log('\n=== T3. Other kinds of rival. P(top 10) ===');
{ const near={name:'near-ceiling',n:2000,mu:0,sd:Math.sqrt(1.25)}, weak={name:'weaker',n:3300,mu:-2,sd:1.2};
  const fields={
    'A: 2000 equal rivals (sd 1)':[{name:'equal',n:2000,mu:0,sd:1}],
    'B: 2000 near the ceiling with a skill spread of 0.5 (sd 1.12) + 3300 weaker (mu -2, sd 1.2)':[near,weak],
    'C: B + 100 bold rivals (mu -0.5, sd 2)':[near,weak,{name:'bold',n:100,mu:-0.5,sd:2}],
    'D: C + 30 truly better rivals (mu +2, sd 1)':[near,weak,{name:'bold',n:100,mu:-0.5,sd:2},{name:'better',n:30,mu:2,sd:1}],
    'E: D with 300 bold rivals':[near,weak,{name:'bold',n:300,mu:-0.5,sd:2},{name:'better',n:30,mu:2,sd:1}],
  };
  const rows=[
    ['1 pick d=0 m=1',[{d:0,m:1}],0], ['1 pick d=0 m=2',[{d:0,m:2}],0], ['1 pick d=-1 m=2',[{d:-1,m:2}],0],
    ['2 picks d=0 m=2 r=0',[{d:0,m:2},{d:0,m:2}],0], ['2 picks d=-1 m=2 r=0',[{d:-1,m:2},{d:-1,m:2}],0],
    ['2 picks d=-1 m=3 r=0',[{d:-1,m:3},{d:-1,m:3}],0], ['1 pick d=+2 m=1',[{d:2,m:1}],0], ['2 picks d=+2 m=2 r=0',[{d:2,m:2},{d:2,m:2}],0],
  ];
  for(const [fname,groups] of Object.entries(fields)){
    let lo=-10,hi=20; for(let i=0;i<80;i++){const mid=(lo+hi)/2; if(Lambda(mid,groups)>K)lo=mid; else hi=mid;} const t=(lo+hi)/2;
    let who=''; for(const q of groups) who+=`  ${q.name} ${(q.n*(1-Phi((t-q.mu)/q.sd))).toFixed(1)}`;
    console.log(fname+`\n   cut-off ${t.toFixed(2)} s; expected top-10 places by group:${who}`);
    let line='  '; for(const [n,p,r] of rows) line+=' '+n+': '+pc(pTop(groups,K,p,r,100000))+' |'; console.log(line);
  }
}

console.log('\n=== T4. Rivals in clusters of near-copies: 40 clusters x 100 teams (cluster shock sd 1, member noise sd w) + 1300 independents (sd 1). P(top 10) ===');
{ function clusterSim(w,meMode,m,d,nRep){ let acc=0; const nC=40,nPer=100,nInd=1300;
    for(let rep=0;rep<nRep;rep++){ const u=new Array(nC); for(let c=0;c<nC;c++)u[c]=gauss();
      const x=(meMode==='indep')? d+m*gauss() : u[0]+w*gauss();
      let L=nInd*(1-Phi(x));
      for(let c=0;c<nC;c++){ const n=(meMode==='member'&&c===0)?nPer-1:nPer; L+=n*(1-Phi((x-u[c])/w)); }
      acc+=poisCDF(K-1,L); } return acc/nRep; }
  for(const w of [0.1,0.3]) console.log(`member noise w=${w}:  independent m=1: ${pc(clusterSim(w,'indep',1,0,200000))} | independent m=2: ${pc(clusterSim(w,'indep',2,0,200000))} | independent m=2, d=-1: ${pc(clusterSim(w,'indep',2,-1,200000))} | member of one cluster: ${pc(clusterSim(w,'member',1,0,200000))}`);
  console.log('reference, 5300 independent rivals: m=1 '+pc(pTop([{n:5300,mu:0,sd:1}],K,[{d:0,m:1}],0))+' | m=2 '+pc(pTop([{n:5300,mu:0,sd:1}],K,[{d:0,m:2}],0)));
}

console.log('\n=== T5. The target decides the sign. N=2000 equal rivals, one pick. P(top k) ===');
{ const g=[{n:2000,mu:0,sd:1}];
  for(const k of [1,10,50,200,500,1000,1500]) console.log(`k=${String(k).padStart(4)}  m=0.5: ${pc(pTop(g,k,[{d:0,m:0.5}],0,100000))} | m=1: ${pc(pTop(g,k,[{d:0,m:1}],0,100000))} | m=2: ${pc(pTop(g,k,[{d:0,m:2}],0,100000))} | m=2 with cost d=-1: ${pc(pTop(g,k,[{d:-1,m:2}],0,100000))}`);
}
