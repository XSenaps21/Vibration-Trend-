import json,math,os
q=lambda a,p=.5:sorted(a)[int(p*(len(a)-1))]
g=lambda a:max(.75*(q(a,.75)-q(a,.25)),.03)
def f(t,v):
	n=len(v)
	y=[math.log10(x)for x in v]
	s=sorted(y)
	for d,j in sorted((s[j]-s[j+1],j)for j in range(n-1)if s[j+1]-s[j]>.17 and s[(j+n)//2]-s[j//2]>.5):
		c=[x>s[j]for x in y]
		p=[i for i in range(n)if c[i]]
		if(1,1)in zip(c,c[1:])and(c!=sorted(c)or-d>.5 and(len(p)<15 or t[p[-1]]-t[p[0]]<14)):
			t,y=[t[i]for i in p],[y[i]for i in p]
			n=len(t)
			break
	if n<15 or t[-1]-t[0]<14:
		return"insufficient_data",None
	s=[2*y[1]-y[2]]+y+[2*y[-2]-y[-3]]
	p=[i for i in range(n)if abs(y[i]-q(s[i:i+3]))<=.25]
	x,z=[t[i]for i in p],[y[i]for i in p]
	m=len(x)
	if m<10:
		return"no_change",None
	w=max(.8,(x[-1]-x[0])/300)
	d={}
	for i in range(m):
		d.setdefault(x[i]//w,[]).append(i)
	b=[*d.values()]
	u=[x[c[0]]for c in b]
	v=[q([z[i]for i in c])for c in b]
	k=len(u)
	o=lambda i:(u[i-1]+u[i])/2
	a=[i for i in range(1,k)if t[5]<=u[i-1]>=t[0]+10 and t[-7]>=u[i]<=t[-1]-14]
	y=lambda i,j:x[i]-x[i-1]>2 and x[j]-x[i]<4 and z[j]<z[i]
	if a:
		i=max(a,key=v.__getitem__)
		h=(q(v[:i])+v[i])/2
		l,c=i,i+1
		while l and v[l-1]>h:
			l-=1
		while c<k and v[c]>h:
			c+=1
		if l in a and c<k and u[-1]-u[c]>1:
			w,d=v[:l],v[c:]
			s,n,h=q(v[l:c]),q(w),g(w)
			i,j=b[l][0],b[c-1][-1]
			if x[j]-x[i]>1 and not y(i,j)and s>q(w+d,.9)+2*h and 2*q(d)<n+s:
				return"spike_recovery",o(l)
		l=sum(v)
		d=[(0,0)]*2
		for i in a:
			c=[j-o(i)for j in u[i:]]
			for s in 0,.5,1,2:
				w=[j**s for j in c]
				h=sum(w)/k
				n=sum(x*y for x,y in zip(w,v[i:]))-h*l
				if n>0:
					d[s>0]=max(d[s>0],(n*n/(sum(x*x for x in w)-k*h*h),i))
		if j:=d[0][1]:
			w,s=v[:j],v[j:]
			l=len(s)
			n,h=q(w),g(w)
			i=[x[i]for i in range(b[j][0],m)if z[i]>n+min(2*h,.2)]
			if len(i)>5 and i[-1]-i[0]>7 and(max(d)[0]>25*h*h and q(s[-l//3:])>q(w,.85)+1.5*h or q(s,.85)-q(w,.9)>.07<q(s,.25)-q(w,.25)and h<.2):
				i=j
				w=v[:max(6,j//2)]
				h=q(w,.85)+g(w)
				while i>a[0]and q(v[i-2:i+1])>h:
					i-=1
				s=v[i:]
				l=len(s)
				if q(s[-l//3:])-q(s[l//4:-l//3])>1.5*g(v[:i])and d[1]>d[0]:
					return"sustained_rise",o(min(i,d[1][1]))
				return"step_stable",o(i)
	for i in range(2,6):
		c=p[m-i]
		s=z[:-i]
		h=q(s,.9)+2*g(s)
		if min(z[-i:])>h and z[-i-1]<=h and 2*t[-1]-t[c-1]-t[c]<14 and not y(m-i,m-1):
			return"insufficient_data",None
	return"no_change",None
a=os.getenv("MAKEFUN_INPUT_DIR","/input")
b=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
os.makedirs(b,exist_ok=1)
for s in os.listdir(a):
	if s[-3:]==".in":
		d=json.load(open(a+"/"+s))
		l,o=f(d["timestamps"],d["values"])
		json.dump(dict(label=l,onset_time=o),open(b+"/"+s[:-2]+"out","w"))
