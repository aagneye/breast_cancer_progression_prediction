'use strict';
function Phi(x){ const z=Math.abs(x)/Math.SQRT2; const t=1/(1+0.5*z);
  const y=t*Math.exp(-z*z-1.26551223+t*(1.00002368+t*(0.37409196+t*(0.09678418+t*(-0.18628806+t*(0.27886807+t*(-1.13520398+t*(1.48851587+t*(-0.82215223+t*0.17087277)))))))));
  return x>=0?1-0.5*y:0.5*y; }
const pc=p=>(100*p).toFixed(p<0.00995?2:1)+'%';
const K=0.027;
console.log('Look-up: chance that ONE pick clears the top-10 line = 1 - Phi((line + cost) / (0.027*sqrt(1-agreement))). In brackets: two such picks with unrelated own parts.');
for(const line of [0.016,0.021,0.026]){
  console.log(`\nline for place 10 = ${line} above the typical honest score`);
  console.log('agreement  ownSD   cost 0          cost 0.003      cost 0.006      cost 0.010      break-even cost vs an ordinary pick (agreement 0.95)');
  for(const rho of [0.95,0.90,0.80,0.70,0.60]){
    const sd=K*Math.sqrt(1-rho); let row=`${rho.toFixed(2)}      ${sd.toFixed(4)} `;
    for(const c of [0,0.003,0.006,0.010]){ const p=1-Phi((line+c)/sd); row+=`  ${pc(p).padStart(6)} (${pc(1-(1-p)*(1-p)).padStart(6)})`; }
    const sd0=K*Math.sqrt(0.05); row+=`   ${(line*(sd/sd0-1)).toFixed(4)}`;
    console.log(row);
  }
}
// checks against the REPORT table (line 0.026, K=0.026)
const K2=0.026, sd=r=>K2*Math.sqrt(1-r), p=(c,r)=>1-Phi((0.026+c)/sd(r));
console.log('\ncheck vs REPORT rows (K=0.026, line 0.026): one alike+one different:',pc(1-(1-p(0,0.95))*(1-p(0.003,0.8))),' two different:',pc(1-Math.pow(1-p(0.003,0.8),2)),' two very different cost .008:',pc(1-Math.pow(1-p(0.008,0.6),2)),' two very different free:',pc(1-Math.pow(1-p(0,0.6),2)));
// top 10% and below-median chances, normal shortcut, N=2000 equal field (unit s)
const z10=1.2816;
console.log('\nTop 10% of an equal field (line 1.28 s) and chance to end below the field median:');
const f=(d,m)=>Phi((z10-d)/m), g=(d,m)=>Phi((0-d)/m);
console.log(' two near-copies ordinary: top10% ~',pc(1-f(0,1)),' below median ~',pc(g(0,1)));
console.log(' ordinary + bold(d=0,m=2) r=0: top10%',pc(1-f(0,1)*f(0,2)),' below median',pc(g(0,1)*g(0,2)));
console.log(' two bold (d=0,m=2) r=0: top10%',pc(1-f(0,2)*f(0,2)),' below median',pc(g(0,2)*g(0,2)));
console.log(' two bold with cost (d=-1,m=2) r=0: top10%',pc(1-f(-1,2)*f(-1,2)),' below median',pc(g(-1,2)*g(-1,2)));
console.log(' two bold with cost (d=-2,m=2) r=0: top10%',pc(1-f(-2,2)*f(-2,2)),' below median',pc(g(-2,2)*g(-2,2)));
// ensemble vs separate: two independent bold deviations (m=2) averaged into one pick -> m=1.414; blend gain g
for(const gain of [0,0.5,1]){ const t=2.5758; console.log(` ensemble of the two bold bets as one pick (m=1.41, d=${gain}): top 10`,pc(1-Phi((t-gain)/Math.SQRT2)),' vs kept apart: ',pc(1-Math.pow(Phi(t/2),2))); }
