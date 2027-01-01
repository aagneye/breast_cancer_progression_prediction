function cTheory(sigma){const s=Math.sqrt(2)*sigma;if(s===0)return 0.5;const N=20000,lim=10*s,h=2*lim/N;let a=0;for(let i=0;i<=N;i++){const d=-lim+i*h;const w=(i===0||i===N)?0.5:1;a+=w*Math.exp(-0.5*(d/s)**2)/(s*Math.sqrt(2*Math.PI))/(1+Math.exp(-Math.abs(d)));}return a*h;}
const v=(p,hr)=>p*(1-p)*Math.log(hr)**2;
const avail={ 'prior line advanced (p.15,HR1.8)':v(.15,1.8),'TFI<=12mo (p.2,HR1.6)':v(.2,1.6),'ECOG>=1 (p.4,HR1.4)':v(.4,1.4),'>=3 sites (p.25,HR1.32)':v(.25,1.32),'grade3 (p.25,HR1.3)':v(.25,1.3),'de novo (p.35,HR1/0.81)':v(.35,1/0.81),'prior chemo adv (p.1,HR1.3)':v(.1,1.3),'fulvestrant (p.15,HR1.13)':v(.15,1.13)};
const miss={ 'liver (p.2,HR2.2)':v(.2,2.2),'PR low (p.25,HR1.3)':v(.25,1.3),'Ki67 high (p.35,HR1.4)':v(.35,1.4)};
const lab={'LDH high (p.25,HR2.0)':v(.25,2.0)};
let s1=0;for(const k in avail){s1+=avail[k];console.log(k,avail[k].toFixed(3));}
console.log('sum available-type factors',s1.toFixed(3),'sigma',Math.sqrt(s1).toFixed(3),'C',cTheory(Math.sqrt(s1)).toFixed(3));
let s2=s1;for(const k in miss){s2+=miss[k];console.log(k,miss[k].toFixed(3));}
console.log('+ liver, PR, Ki67',s2.toFixed(3),'C',cTheory(Math.sqrt(s2)).toFixed(3));
let s3=s2;for(const k in lab){s3+=lab[k];}
console.log('+ LDH',s3.toFixed(3),'C',cTheory(Math.sqrt(s3)).toFixed(3));
// Jinks et al empirical conversion (recalled): D = 5.50(c-0.5)+10.26(c-0.5)^3
for(const c of [0.60,0.65,0.70,0.74,0.75,0.80]){const D=5.5*(c-.5)+10.26*(c-.5)**3;const sig=D/Math.sqrt(8/Math.PI);console.log('Jinks c',c,'D',D.toFixed(2),'sigma',sig.toFixed(3),'HR/SD',Math.exp(sig).toFixed(2),'exp(D)',Math.exp(D).toFixed(2));}
// variance multiple needed
const sg=c=>{let lo=0,hi=6;for(let k=0;k<60;k++){const m=(lo+hi)/2;if(cTheory(m)<c)lo=m;else hi=m;}return (lo+hi)/2;};
for(const c of [0.67,0.68,0.70,0.72,0.75]){console.log('to go 0.65 ->',c,'PI variance must rise x',(sg(c)**2/sg(0.65)**2).toFixed(2));}
// attenuation: score = eta + noise (imperfect model), C vs correlation r between model score and true PI for sigma giving oracle 0.70, 0.75
function cImperfect(sigma,r,M){let seed=12345;function rnd(){seed|=0;seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296;}
function norm(){let u=0,w=0;while(u===0)u=rnd();while(w===0)w=rnd();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*w);}
let acc=0;for(let i=0;i<M;i++){const e1=sigma*norm(),e2=sigma*norm();const s1=r*e1/sigma+Math.sqrt(1-r*r)*norm(),s2=r*e2/sigma+Math.sqrt(1-r*r)*norm();const p=1/(1+Math.exp(-(e1-e2)));acc+= (s1>s2)?p:1-p;}return acc/M;}
for(const c0 of [0.70,0.75,0.80]){const s=sg(c0);let out='oracle '+c0+': ';for(const r of [1,0.9,0.8,0.7,0.6,0.5]){out+=`r=${r}->${cImperfect(s,r,1500000).toFixed(3)}  `;}console.log(out);}
