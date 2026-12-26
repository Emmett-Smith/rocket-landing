# When real boosters lit their landing engine, and how fast they were going from there to the ground. Smooths the webcast numbers.
import json,os
here=os.path.dirname(os.path.abspath(__file__)); out={}
for f in ["SpaceX_CRS-11","SpaceX_CRS-12","SAOCOM_1A","Iridium_NEXT_3","Iridium_NEXT_8"]:
    d=json.load(open(f"{here}/raw/{f}.json")); lit=json.load(open(f"{here}/raw/{f}.events.json"))["landing_start"]; T,V,H=d["time"],d["velocity"],d["altitude"]
    def at(t,X,w):
        k=[i for i in range(len(T)) if abs(T[i]-t)<=w]
        if len(k)<8: return None
        n=len(k); a=sum(T[i] for i in k)/n; b=sum(X[i] for i in k)/n; s=sum((T[i]-a)**2 for i in k); c=sum((T[i]-a)*(X[i]-b) for i in k)
        return b+c/s*(t-a)
    c=[]; t=lit
    while t<T[-1]-.3:
        v,h=at(t,V,.8),at(t,H,2)
        if v is None or v<6: break
        c.append([round(t-lit,1),round(max(h,0)*1000),round(v,1)]); t+=1
    out[f]={"lit":c[0][1],"speed":c[0][2],"secs":c[-1][0],"end":c[-1][2],"curve":c}
    print(f,"lit at",c[0][1],"m",c[0][2],"m/s, followed for",c[-1][0],"s to",c[-1][2],"m/s, average braking",round((c[0][2]-c[-1][2])/c[-1][0],1),"m/s2")
json.dump(out,open(f"{here}/burns.json","w"))
