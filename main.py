import glob,json,math,os
q=lambda a,p=.5:sorted(a)[int(p*(len(a)-1))]
g=lambda a:max(.75*(q(a,.75)-q(a,.25)),.07)
def f(timestamps,values):
	t,y=timestamps,[math.log(i)for i in values]
	n=len(y)
	if n<15 or t[-1]-t[0]<14:return dict(label="insufficient_data",onset_time=None)
	s=sorted(y)
	d,j=max((s[i+1]-s[i],i)for i in range(1,n-5))
	p=[i for i in range(n)if y[i]>s[j]]
	if d>.4 and s[(j+n)//2]-s[j//2]>1.15 and(p[0]<=j or d>1.15 and(n-j<16 or t[-1]-t[j+1]<14)):
		t,y=[t[i]for i in p],[y[i]for i in p]
		n=len(t)
		if n<15 or t[-1]-t[0]<14:return dict(label="insufficient_data",onset_time=None)
	d={}
	for i in range(n):d.setdefault(t[i]//1,[]).append(y[i])
	u=[*d]
	v=[q(d[i])for i in u]
	n=len(u)
	a=[i for i in range(1,n)if u[i-1]-t[0]>=10 and t[-1]-u[i]>=14]
	if a:
		i=max(a,key=lambda i:v[i])
		h=(q(v[:i])+v[i])/2
		j=c=i
		while j and v[j-1]>h:j-=1
		while c<n and v[c]>h:c+=1
		if a[0]<=j<c-1<n-2:
			w,d,s=v[:j],v[c:],q(v[j:c])
			if s>q(w+d,.9)+2*g(w)and 5*q(d)<3*q(w)+2*s and(j<i or u[j]-u[j-1]<2):return dict(label="spike_recovery",onset_time=(u[j-1]+u[j]+1)/2)
		s=sum(v)
		j=max(a,key=lambda i:(i*s-n*sum(v[:i]))/(i*(n-i))**.5)
		w,s=v[:j],v[j:]
		if q(s,.25)-q(w,.25)>g(w)<q(s,.9)-q(w,.9):
			w=v[:j//2+3]
			while j>a[0]and q(v[j-2:j+1])>q(w,.6)+g(w):j-=1
			s=v[j:]
			c=len(s)
			return dict(label="sustained_rise"if q(s[-c//3:])-q(s[c//3:-c//3])>g(w)else"step_stable",onset_time=(u[j-1]+u[j]+1)/2)
	for i in range(2,6):
		s=v[:-i+1]or v
		h=q(s,.9)+2*g(s)
		if min(y[-i-2:-i])<=h<min(y[-i:])and 2*t[-1]-t[-i-1]-t[-i]<14 and y[-1]>=y[-i]-g(s):return dict(label="insufficient_data",onset_time=None)
	return dict(label="no_change",onset_time=None)
for i in glob.glob(os.environ.get("MAKEFUN_INPUT_DIR","/input")+"/*.in"):
	json.dump(f(**json.load(open(i))),open(os.environ.get("MAKEFUN_OUTPUT_DIR","/output")+"/"+os.path.basename(i)[:-2]+"out","w"))
