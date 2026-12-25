/* Many landings on seeds never used while tuning (tuning used 1-40). node montecarlo.js run <part> <parts>, then node montecarlo.js merge */
const fs=require("fs"),{Flight}=require("./sim.js");
const C=[];const add=(name,n,o)=>C.push({name,n,o});
for(const nav of["kalman","raw","truth"])add("normal|"+nav,500,{nav});
for(const w of[0,3,9,12])for(const nav of["kalman","raw"])add("wind "+w+"|"+nav,150,{nav,wind:w,gust:w/4});
const F={"GPS lost below 1500 m":{gps:1500},"GPS lost below 300 m":{gps:300},"Radar altimeter dead":{radar:1e9},"Engine 15% weak":{thrust:1e9},"Engine nozzle stuck below 100 m":{gimbal:100},"14 m/s side gust below 200 m":{gust:200}};
for(const f in F)for(const nav of["kalman","raw"])add(f+"|"+nav,150,{nav,faults:F[f]});
if(process.argv[2]==="run"){const part=+process.argv[3],parts=+process.argv[4],out=[];let j=0;
 for(const c of C)for(let i=0;i<c.n;i++)if(j++%parts===part){const r=new Flight({seed:20001+i,...c.o}).run();out.push([c.name,i,+r.ok,+r.down.toFixed(3),+r.side.toFixed(3),+(r.tilt*57.29578).toFixed(2),+r.x.toFixed(2),+r.y.toFixed(2),+r.fuel.toFixed(0),+r.nees.toFixed(2),r.why.join("+")]);}
 fs.writeFileSync(`/tmp/rocket_mc_${part}.json`,JSON.stringify(out));console.log(part,out.length);}
else{const all=[];for(const f of fs.readdirSync("/tmp"))if(/^rocket_mc_\d+\.json$/.test(f))all.push(...JSON.parse(fs.readFileSync("/tmp/"+f)));
 const wil=(k,n)=>{const z=1.96,p=k/n,d=1+z*z/n,m=(p+z*z/2/n)/d,h=z*Math.sqrt(p*(1-p)/n+z*z/4/n/n)/d;return[m-h,m+h].map(x=>+x.toFixed(3));},med=a=>a.slice().sort((x,y)=>x-y)[a.length>>1],R={};
 for(const c of C){const r=all.filter(x=>x[0]===c.name);if(r.length!==c.n)throw Error(c.name+" "+r.length);const k=r.reduce((s,x)=>s+x[2],0),why={};r.forEach(x=>x[10]&&x[10].split("+").forEach(w=>why[w]=(why[w]||0)+1));
  R[c.name]={n:c.n,ok:k,rate:+(k/c.n).toFixed(3),ci:wil(k,c.n),down:med(r.map(x=>x[3])),side:med(r.map(x=>x[4])),tilt:med(r.map(x=>x[5])),miss:med(r.map(x=>Math.hypot(x[6],x[7]))),nees:+(r.reduce((s,x)=>s+x[9],0)/c.n).toFixed(2),why,pts:/^normal/.test(c.name)?r.sort((a,b)=>a[1]-b[1]).map(x=>[x[6],x[7],x[2]]):undefined};
  console.log(c.name.padEnd(42),`${k}/${c.n}`,R[c.name].ci.join("-"),"down",R[c.name].down,"side",R[c.name].side,"miss",R[c.name].miss.toFixed(1),"nees",R[c.name].nees,JSON.stringify(why));}
 fs.writeFileSync("web/results.js","window.MC="+JSON.stringify(R)+";\n");}
