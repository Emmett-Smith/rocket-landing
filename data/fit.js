/* Fit the booster's drag from real webcasts, using two flights, then predict the others.
   Between the entry burn and the landing burn the engines are off, so speed and height follow from drag and gravity alone. */
const fs=require("fs"),path=require("path"),R=require("../sim.js"),dir=path.join(__dirname,"raw");
const flights={ // name: [coast start, coast end] seconds, after the entry burn and before the landing burn
 "SpaceX_CRS-11":[386,428],"Iridium_NEXT_3":[358,410],"SpaceX_CRS-12":[387,432],"Iridium_NEXT_8":[355,403],"SAOCOM_1A":[389,435],"FormoSat-5":[580,617],"SES-11":[410.5,429],"KoreaSat_5A":[412,426.5],"BulgariaSat-1":[408,427]};
const train=["SpaceX_CRS-11","Iridium_NEXT_3"],MK=[0,.7,.95,1.2,1.7,2.3,3,4,6];
function load(f){ const d=JSON.parse(fs.readFileSync(path.join(dir,f+".json")));return d.time.map((t,i)=>({t,v:d.velocity[i],h:d.altitude[i]*1000})); }
/* local straight-line fit, because height is only given to 100 m and speed to 1 km/h */
function at(D,t,w,key){ const k=D.filter(d=>Math.abs(d.t-t)<=w),n=k.length;if(n<8)return null;let a=0,b=0,s=0,c=0;for(const d of k){a+=d.t/n;b+=d[key]/n;}for(const d of k){s+=(d.t-a)**2;c+=(d.t-a)*(d[key]-b);}return{x:b+c/s*(t-a),d:c/s}; }
/* Speed predicted from one starting speed. Height comes from the webcast, because real boosters glide sideways on their way down
   and a plain fall would not. Gravity pulls along the path by (down speed / speed); drag does the rest. */
function track(D,a,b){const T=[],n=Math.round((b-a)/.5);for(let i=0;i<=n;i++){const t=a+i*.5,h=at(D,t,2.2,"h");T.push(h?{t,h:h.x,d:h.d}:null);}return T;}
function run(X,kd){let v=X.v0;const out=[];for(let i=0;i<X.T.length;i++){const p=X.T[i];if(!p)continue;out.push({t:p.t,h:p.h,v});const q=X.T[i+1];if(!q)continue;for(let k=0;k<10;k++){const f=(k+.5)/10,h=p.h+(q.h-p.h)*f,d=p.d+(q.d-p.d)*f,A=R.air(h);v+=(R.grav(h)*Math.min(1,-d/v)-.5*A.rho*v*v*kd(v/A.a))*.05;}}return out;}
const interp=(X,Y,m)=>{let i=0;while(i<X.length-2&&m>X[i+1])i++;return Y[i]+(Y[i+1]-Y[i])*Math.min(1,Math.max(0,(m-X[i])/(X[i+1]-X[i])));};
const data={};for(const[f,[a,b]]of Object.entries(flights)){const D=load(f).filter(d=>d.t>a-4&&d.t<b+4);const T=track(D,a,b);data[f]={D,a,b,T,v0:at(D,a,1,"v").x};}
const errs=(f,kd)=>{const{D}=data[f];return run(data[f],kd).map(p=>{const v=at(D,p.t,.8,"v");return v&&{t:p.t,h:p.h,real:v.x,sim:p.v};}).filter(Boolean);};
/* least squares by coordinate search, drag times area over mass at each Mach number */
let Y=MK.map(()=>4.5e-4),step=1e-4;const cost=Y=>train.reduce((s,f)=>s+errs(f,m=>interp(MK,Y,m)).reduce((q,e)=>q+(e.sim-e.real)**2,0),0)+Y.reduce((s,y,i)=>s+(i?((y-Y[i-1])*2e4)**2:0),0);
let c=cost(Y);while(step>1e-6){let any=false;for(let i=0;i<Y.length;i++)for(const d of[step,-step]){const Z=Y.slice();Z[i]=Math.max(1e-5,Z[i]+d);const e=cost(Z);if(e<c){c=e;Y=Z;any=true;break;}}if(!any)step/=2;}
const out={mach:MK,cdaOverM:Y,flights:{}};console.log("fit",MK.map((m,i)=>`M${m}:${(Y[i]*1e4).toFixed(2)}`).join(" "));
for(const f in flights){const e=errs(f,m=>interp(MK,Y,m)),rms=Math.sqrt(e.reduce((s,x)=>s+(x.sim-x.real)**2,0)/e.length),wr=Math.max(...e.map(x=>Math.abs(x.sim-x.real))),pc=100*Math.sqrt(e.reduce((s,x)=>s+((x.sim-x.real)/x.real)**2,0)/e.length),z=e[e.length-1];
 out.flights[f]={train:train.includes(f),rms,worst:wr,pct:pc,curve:e.map(x=>[+x.t.toFixed(1),Math.round(x.h),+x.real.toFixed(1),+x.sim.toFixed(1)])};
 console.log((train.includes(f)?"fit  ":"held ")+f.padEnd(16),`from ${(e[0].h/1000).toFixed(1)} km ${data[f].v0.toFixed(0)} m/s`,`rms ${rms.toFixed(1)} m/s (${pc.toFixed(1)}%) worst ${wr.toFixed(0)}`,`end real ${z.real.toFixed(0)} sim ${z.sim.toFixed(0)} at ${(z.h/1000).toFixed(1)} km`);}
fs.writeFileSync(path.join(__dirname,"drag.json"),JSON.stringify(out));
