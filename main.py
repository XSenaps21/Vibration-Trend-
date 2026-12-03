import glob,json,math,os
q=lambda a,p=.5:sorted(a)[int(p*(len(a)-1))]
g=lambda a:max(.78*(q(a,.75)-q(a,.25)),.032)
def f(timestamps,values):
	t=timestamps
	y=[math.log10(i)for i in values]
	s=sorted(y)
	n=len(y)
	d,j=max((s[i+1]-s[i],i)for i in range(1,n-2))
	p=[i for i in range(n)if y[i]>s[j]]
	if d>.17 and s[(j+n)//2]-s[j//2]>.5 and(p[0]<=j or d>.5 and(len(p)<15 or t[p[-1]]-t[p[0]]<14)):
		t,y=[t[i]for i in p],[y[i]for i in p]
	n=len(t)
	if n<15 or t[-1]-t[0]<14:
		return dict(label="insufficient_data",onset_time=None)
	s=[2*y[1]-y[2],*y,2*y[-2]-y[-3]]
	p=[i for i in range(n)if abs(y[i]-q(s[i:i+3]))<=.25]
	z=[y[i]for i in p]
	d={}
	for i in p:
		d.setdefault(t[i]//.8,[]).append(y[i])
	u=[i*.8+.4 for i in d]
	v=[q(i)for i in d.values()]
	k=len(u)
	a=[i for i in range(1,k)if u[i-1]>=t[0]+10 and u[i]<=t[-1]-14]
	o=lambda i:(u[i-1]+u[i])/2
	if a:
		i=max(a,key=lambda i:v[i])
		h=(q(v[:i])+v[i])/2
		l=c=i
		while l and v[l-1]>h:
			l-=1
		while c<k and v[c]>h:
			c+=1
		if a[0]<=l<c-1<k-2:
			w,d,s=v[:l],v[c:],q(v[l:c])
			if s>q(w+d,.9)+2*g(w)and 5*q(d)<3*q(w)+2*s and(l<i or u[l]-u[l-1]<=2):
				return dict(label="spike_recovery",onset_time=o(l))
		l=sum(v)
		d=[(0,0)]*2
		for i in a[::-len(a)//60]:
			for s in 0,.5,1,2:
				w=[(x-u[i-1])**s for x in u[i:]]
				h=sum(w)/k
				n=sum(x*y for x,y in zip(w,v[i:]))-h*l
				d[s>0]=max(d[s>0],((n>0)*n*n/(sum(x*x for x in w)-k*h*h),i))
		j=d[0][1]
		w,s=v[:j],v[j:]
		if min(q(s,.25)-q(w,.25),q(s,.85)-q(w,.9))>g(w):
			w=v[:max(6,j//2)]
			while j>a[0]and q(v[j-2:j+1])>q(w,.85)+g(w):
				j-=1
			s=v[j:]
			l=len(s)
			if q(s[-l//3:])-q(s[l//4:-l//3])>g(v[:j]):
				return dict(label="sustained_rise",onset_time=o(min(j,d[1][1])))
			return dict(label="step_stable",onset_time=o(j))
	for i in range(2,min(6,len(p))):
		c=p[-i]
		s=z[:-i]
		h=q(s,.9)+2*g(s)
		if z[-i-1]<=h<min(z[-i:])and 2*t[-1]-t[c-1]-t[c]<14 and(z[-1]>=z[-i]or t[c]-t[p[-i-1]]<=2):
			return dict(label="insufficient_data",onset_time=None)
	return dict(label="no_change",onset_time=None)
for s in glob.glob(os.environ.get("MAKEFUN_INPUT_DIR","/input")+"/*.in"):
	json.dump(f(**json.load(open(s))),open(os.environ.get("MAKEFUN_OUTPUT_DIR","/output")+"/"+os.path.basename(s)[:-2]+"out","w"))