static double sm[10],sj[10];
/*************FITI*********************************************/
void fiti(ns1,ns2,k1,k2,ap,e,fi,ti)
int ns1,ns2,k1,k2;
double ap[20][2],e[10],fi[20][2],ti[10];
{
if(!((ns1==0)||(k1==0)))
{
fi[ns1][1]=-sm[k1]*ap[ns1][1];
fi[ns1][2]=-sm[k1]*(ap[ns1][2]+9.81);
ti[k1]=-sj[k1]*e[k1];
}
if(!((ns2==0)||(k2==0)))
{
fi[ns2][1]=-sm[k2]*ap[ns2][1];
fi[ns2][2]=-sm[k2]*(ap[ns2][2]+9.81);
ti[k2]=-sj[k2]*e[k2];
	}
}
/*****************BARF***********************************************/
void barf(n1,ns1,nn1,k1,p,ap,e,fr,tb)
int n1,ns1,nn1,k1;
double *tb;
double p[20][2],ap[20][2],e[10],fr[20][2];
{
static double fi[20][2],ti[10],f[20][2];
double ps11x,ps11y,pn11x,pn11y,fim1,fnm1;
fiti(ns1,0,k1,0,ap,e,fi,ti);
f[nn1][1]=-fr[nn1][1];
f[nn1][2]=-fr[nn1][2];
ps11x=p[ns1][1]-p[n1][1];
ps11y=p[ns1][2]-p[n1][2];
pn11x=p[nn1][1]-p[n1][1];
pn11y=p[nn1][2]-p[n1][2];
fim1=ps11x*fi[ns1][2]-ps11y*fi[ns1][1];
fnm1=pn11x*f[nn1][2]-pn11y*f[nn1][1];
*tb=-(fim1+fnm1+ti[k1]);
fr[n1][1]=-(fi[ns1][1]+f[nn1][1]);
fr[n1][2]=-(fi[ns1][2]+f[nn1][2]);
}
/********************RRRF*****************************************/
void rrrf(n1,n2,n3,ns1,ns2,nn1,nn2,nexf,k1,k2,p,vp,ap,t,w,e,fr)
int n1,n2,n3,ns1,ns2,nn1,nn2,nexf,k1,k2;
double p[20][2],vp[20][2],ap[20][2],t[10],w[10],e[10],fr[20][2];
{
static double fi[20][2],ti[10],fe[20][2],f[20][2];
double p23x,p23y,ps23x,ps23y,pn23x,pn23y,p21x,p21y;
double ps21x,ps21y,pn21x,pn21y,ps11x,ps11y,pn11x,pn11y;
double si1,si2,si31,si32,si41,si42,sgm1,sgm2,cc,dd,ff;
fiti(ns1,ns2,k1,k2,ap,e,fi,ti);
if(nexf!=0)
	{
	extf(p,vp,ap,t,w,e,nexf,fe);
	}
f[nn1][1]=-fr[nn1][1];
f[nn1][2]=-fr[nn1][2];
f[nn2][1]=-fr[nn2][1];
f[nn2][2]=-fr[nn2][2];
if(nexf==nn1)
	{
f[nn1][1]=fe[nexf][1];
f[nn1][2]=fe[nexf][2];
	}
if(nexf==nn2)
	{
f[nn2][1]=fe[nexf][1];
f[nn2][2]=fe[nexf][2];
	}
p23x=p[n2][1]-p[n3][1];
p23y=p[n2][2]-p[n3][2];
ps23x=p[ns2][1]-p[n3][1];
ps23y=p[ns2][2]-p[n3][2];
pn23x=p[nn2][1]-p[n3][1];
pn23y=p[nn2][2]-p[n3][2];
p21x=p[n2][1]-p[n1][1];
p21y=p[n2][2]-p[n1][2];
ps21x=p[ns2][1]-p[n1][1];
ps21y=p[ns2][2]-p[n1][2];
pn21x=p[nn2][1]-p[n1][1];
pn21y=p[nn2][2]-p[n1][2];
ps11x=p[ns1][1]-p[n1][1];
ps11y=p[ns1][2]-p[n1][2];
pn11x=p[nn1][1]-p[n1][1];
pn11y=p[nn1][2]-p[n1][2];
si1=ps23x*fi[ns2][2]-ps23y*fi[ns2][1];
si2=pn23x*f[nn2][2]-pn23y*f[nn2][1]+ti[k2];
si31=ps21x*fi[ns2][2]-ps21y*fi[ns2][1];
si32=pn21x*f[nn2][2]-pn21y*f[nn2][1]+ti[k1];
si41=ps11x*fi[ns1][2]-ps11y*fi[ns1][1];
si42=pn11x*f[nn1][2]-pn11y*f[nn1][1]+ti[k2];
sgm1=-(si1+si2);
sgm2=-(si31+si32+si41+si42);
cc=sgm2*p23y-sgm1*p21y;
dd=sgm2*p23x-sgm1*p21x;
ff=p21x*p23y-p23x*p21y;
fr[n2][1]=dd/ff;
fr[n2][2]=cc/ff;
fr[n1][1]=-(fi[ns1][1]+f[nn1][1]+fi[ns2][1]+f[nn2][1]+fr[n2][1]);
fr[n1][2]=-(fi[ns1][2]+f[nn1][2]+fi[ns2][2]+f[nn2][2]+fr[n2][2]);
fr[n3][1]=-(fr[n2][1]+fi[ns2][1]+f[nn2][1]);
fr[n3][2]=-(fr[n2][2]+fi[ns2][2]+f[nn2][2]);
}
/*********************RRPF***************************************/
void rrpf(n1,n2,n3,ns1,ns2,nn1,nn2,nexf,k1,k2,p,vp,ap,t,w,e,fr)
int n1,n2,n3,ns1,nn1,nn2,nexf,k1,k2;
double p[20][2],vp[20][2],ap[20][2];
double t[10],w[10],e[10],fr[20][2];
{
static double fi[20][2],ti[10],fe[20][2],f[20][2],fk[20][2],
pk[10][2];
double p13x,p13y,ps13x,ps13y,pn13x,pn13y,si1,si2,sgm1,sgm2,fim13;
double fnm13,ff,cc,dd,ps23x,ps23y,pn23x,pn23y,fim23,fnm23,aa,pk3x,
pk3y;
fiti(ns1,ns2,k1,k2,ap,e,fi,ti);
if(nexf!=0)
	{
	extf(p,vp,ap,t,w,e,nexf,fe);
	}
f[nn1][1]=-fr[nn1][1];
f[nn1][2]=-fr[nn1][2];
f[nn2][1]=-fr[nn2][1];
f[nn2][2]=-fr[nn2][2];
if(nexf==nn1)
	{
f[nn1][1]=fe[nexf][1];
f[nn1][2]=fe[nexf][2];
	}
if(nexf==nn2)
	{
f[nn2][1]=fe[nexf][1];
f[nn2][2]=fe[nexf][2];
	}
p13x=p[n1][1]-p[n3][1];
p13y=p[n1][2]-p[n3][2];
ps13x=p[ns1][1]-p[n3][1];
ps13y=p[ns1][2]-p[n3][2];
pn13x=p[nn1][1]-p[n3][1];
pn13x=p[nn1][1]-p[n3][1];
pn13y=p[nn1][2]-p[n3][2];
si1=(fi[ns1][1]+f[nn1][1]+fi[ns2][1]+f[nn2][1])*cos(t[k2]);
si2=(fi[ns1][2]+f[nn1][2]+fi[ns2][2]+f[nn2][2])*sin(t[k2]);
sgm1=-(si1+si2);
fim13=ps13x*fi[ns1][2]-ps13y*fi[ns1][1];
fnm13=pn13x*f[nn1][2]-pn13y*f[nn1][1];
sgm2=-(fim13+fnm13+ti[k1]);
ff=p13x*cos(t[k2])+p13y*sin(t[k2]);
cc=sgm1*p13x-sgm2*sin(t[k2]);
dd=sgm1*p13y+sgm2*cos(t[k2]);
fr[n1][1]=cc/ff;
fr[n1][2]=dd/ff;
fr[n3][1]=fi[ns1][1]+fr[n1][1]+f[nn1][1];
fr[n3][2]=fi[ns1][2]+fr[n1][2]+f[nn1][2];
fk[k2][1]=-(fi[ns2][1]+fr[n3][1]+f[nn2][1]);
fk[k2][2]=-(fi[ns2][2]+fr[n3][2]+f[nn2][2]);
ps23x=p[ns2][1]-p[n3][1];
ps23y=p[ns2][2]-p[n3][2];
pn23x=p[nn2][1]-p[n3][1];
pn23y=p[nn2][2]-p[n3][2];
fim23=ps23x*fi[ns2][2]-ps23y*fi[ns2][1];
fnm23=pn23x*f[nn2][2]-pn23y*f[nn2][1];
aa=-(fim23+fnm23+ti[k2]);
if(t[k2]==(2.0*atan(1.0)))
	{
pk[k2][1]=p[n3][1];
pk[k2][2]=-aa/fk[k2][1];
	}
	else
	{
pk3x=aa/(fk[k2][2]-fk[k2][1]*sin(t[k2])/cos(t[k2]));
pk3y=pk3x*sin(t[k2])/cos(t[k2]);
pk[k2][1]=pk3x+p[n3][1];
pk[k2][2]=pk3y+p[n3][2];
       }
fr[n2][1]=fk[k2][1];
fr[n2][2]=fk[k2][2];
p[n2][1]=pk[k2][1];
p[n2][2]=pk[k2][2];
}
/*************************RPRF**************************************/
void rprf(n1,n2,ns1,ns2,nn1,nn2,nexf,k1,k2,p,vp,ap,t,w,e,fr,fk,pk)
int n1,n2,ns1,ns2,nn1,nn2,nexf,k1,k2;
double p[20][2],vp[20][2],ap[20][2],t[10],w[10],e[10];
double fr[20][2],fk[20][2],pk[10][2];
{
static double fi[20][2],ti[10],fe[20][2],f[20][2];
double p21x,p21y,ps21x,ps21y,pn21x,pn21y;
double ps11x,ps11y,pn11x,pn11y,si21,si22;
double si11,si12,si1,si2,aa,bb,sgm1,sgm2;
double ff,cc,dd,ps22x,ps22y,pn22x,pn22y;
double fsm22,fnm22,fm2,pk2x,pk2y;
fiti(ns1,ns2,k1,k2,ap,e,fi,ti);
if(nexf!=0)
	{
extf(p,vp,ap,t,w,e,nexf,fe);
	}
f[nn1][1]=-fr[nn1][1];
f[nn1][2]=-fr[nn1][2];
f[nn2][1]=-fr[nn2][1];
f[nn2][2]=-fr[nn2][2];
if(nexf==nn1)
	{
f[nn1][1]=fe[nexf][1];
f[nn1][2]=fe[nexf][2];
	}
if(nexf==nn2)
	{
f[nn2][1]=fe[nexf][1];
f[nn2][2]=fe[nexf][2];
	}
p21x=p[n2][1]-p[n1][1];
p21y=p[n2][2]-p[n1][2];
ps21x=p[ns2][1]-p[n1][1];
ps21y=p[ns2][2]-p[n1][2];
pn21x=p[nn2][1]-p[n1][1];
pn21y=p[nn2][2]-p[n1][2];
ps11x=p[ns1][1]-p[n1][1];
ps11y=p[ns1][2]-p[n1][2];
pn11x=p[nn1][1]-p[n1][1];
pn11y=p[nn1][2]-p[n1][2];
si21=ps21x*fi[ns2][2]-ps21y*fi[ns2][1];
si22=pn21x*f[nn2][2]-pn21y*f[nn2][1]+ti[k2];
si11=ps11x*fi[ns1][2]-ps11y*fi[ns1][1];
si12=pn11x*f[nn1][2]-pn11y*f[nn1][1]+ti[k1];
si1=si11+si12;
si2=si21+si22;
aa=fi[ns2][1]+f[nn2][1];
bb=fi[ns2][2]+f[nn2][2];
sgm1=-(aa*cos(t[k1])+bb*sin(t[k1]));
sgm2=-(si1+si2);
ff=p21x*cos(t[k1])+p21y*sin(t[k1]);
cc=p21x*sgm1-sgm2*sin(t[k1]);
dd=p21y*sgm1+sgm2*cos(t[k1]);
fr[n2][1]=cc/ff;
fr[n2][2]=dd/ff;
fr[n1][1]=-(fi[ns1][1]+f[nn1][1]+aa+fr[n2][1]);
fr[n1][2]=-(fi[ns1][2]+f[nn1][2]+bb+fr[n2][2]);
fk[k2][1]=-(fi[ns2][1]+f[nn2][1]+fr[n2][1]);
fk[k2][2]=-(fi[ns2][2]+f[nn2][2]+fr[n2][2]);
ps22x=p[ns2][1]-p[n2][1];
ps22y=p[ns2][2]-p[n2][2];
pn22x=p[nn2][1]-p[n2][1];
pn22y=p[nn2][2]-p[n2][2];
fsm22=ps22x*fi[ns2][2]-ps22y*fi[ns2][1];
fnm22=pn22x*f[nn2][2]-pn22y*f[nn2][1];
fm2=-(fsm22+fnm22+ti[k2]);
pk2x=fm2/(fk[k2][2]-fk[k2][1]*sin(t[k1])/cos(t[k1]));
pk2y=pk2x*sin(t[k1])/cos(t[k1]);
pk[k2][1]=p[n2][1]+pk2x;
pk[k2][2]=p[n2][2]+pk2y;
}
/************************PRPF***************************************/
void prpf(n1,n2,n3,ns1,ns2,nn1,nn2,nexf,k1,k2,k3,k4,p,vp,ap,
t,w,e,fr,fk,pk)
int n1,n2,n3,ns1,ns2,nn1,nn2,nexf,k1,k2,k3,k4;
double p[20][2],vp[20][2],ap[20][2];
double t[10],w[10],e[10],fr[20][2],fk[20][2],pk[10][2];
{
static double fi[20][2],ti[10],fe[20][2],f[20][2];
double  ps13x,ps13y,pn13x,pn13y,ps23x,ps23y,pn23x,pn23y;
double bb1,bb2,bb,e3,tan3,si1,si2,sgm1,pk13x,pk13y,si3,si4;
double sgm2,e4,tan4,pk23x,pk23y;
fiti(ns1,ns2,k1,k2,ap,e,fi,ti);
if(nexf!=0)
	{
extf(p,vp,ap,t,w,e,nexf,fe);
	}
f[nn1][1]=-fr[nn1][1];
f[nn1][2]=-fr[nn1][2];
f[nn2][1]=-fr[nn2][1];
f[nn2][2]=-fr[nn2][2];
if(nexf==nn1)
{
f[nn1][1]=fe[nexf][1];
f[nn1][2]=fe[nexf][2];
	}
if(nexf==nn2)
	{
f[nn2][1]=fe[nexf][1];
f[nn2][2]=fe[nexf][2];
	}
ps13x=p[ns1][1]-p[n3][1];
ps13y=p[ns1][2]-p[n3][2];
pn13x=p[nn1][1]-p[n3][1];
pn13y=p[nn1][2]-p[n3][2];
ps23x=p[ns2][1]-p[n3][1];
ps23y=p[ns2][2]-p[n3][2];
pn23x=p[nn2][1]-p[n3][1];
pn23y=p[nn2][2]-p[n3][2];
bb1=(fi[ns1][2]+f[nn1][2]+fi[ns2][2]+f[nn2][2])*sin(t[k4]);
bb2=(fi[ns1][2]+f[nn1][1]+fi[ns2][1]+f[nn2][1])*cos(t[k4]);
bb=-(bb1+bb2);
e3=fabs(cos(t[k3]));
if(e3<0.0001)
{
fk[k1][2]=0;
fk[k1][1]=bb/cos(t[k4]);
	}
	else
	{
tan3=sin(t[k3])/cos(t[k3]);
fk[k1][2]=bb/(sin(t[k4])-tan3*cos(t[k4]));
fk[k1][1]=-fk[k1][2]*tan3;
	}
fr[n3][1]=fk[k1][1]+fi[ns1][1]+f[nn1][1];
fr[n3][2]=fk[k1][2]+fi[ns1][2]+f[nn1][2];
fk[k2][1]=-(fr[n3][1]+fi[ns2][1]+f[nn2][1]);
fk[k2][2]=-(fr[n3][2]+fi[ns2][2]+f[nn2][2]);
si1=ps13x*fi[ns1][2]-ps13y*fi[ns1][1];
si2=pn13x*f[nn1][2]-pn13y*f[nn1][1];
sgm1=-(si1+si2+ti[k1]);
if(e3<0.0001)
	{
pk13x=0;
pk13y=-sgm1/fk[k1][1];
	}
else
	{
pk13x=sgm1/(fk[k1][2]-fk[k1][1]*tan3);
pk13y=pk13x*tan3;
	}
pk[k1][1]=p[n3][1]+pk13x;
pk[k1][2]=p[n3][2]+pk13y;
si3=ps23x*fi[ns2][2]-ps23y*fi[ns2][1];
si4=pn23x*f[nn2][2]-pn23y*f[nn2][1];
sgm2=-(si3+si4+ti[k2]);
e4=fabs(cos(t[k4]));
if(e4<0.0001)
	{
	pk23x=0.0;
	pk23y=-sgm2/fk[k2][1];
	}
	else
	{
tan4=sin(t[k4])/cos(t[k4]);
pk23x=sgm2/(fk[k2][2]-fk[k2][1]*tan4);
pk23y=pk23x*tan4;
	}
pk[k2][1]=p[n3][1]+pk23x;
pk[k2][2]=p[n3][2]+pk23y;
fr[n1][1]=fk[k1][1];
fr[n1][2]=fk[k1][2];
fr[n2][1]=fk[k2][1];
fr[n2][2]=fk[k2][2];
p[n1][1]=pk[k1][1];
p[n1][2]=pk[k1][2];
p[n2][1]=pk[k2][1];
p[n2][2]=pk[k2][2];
}
/****************************RPPF***************************************/
void rppf(n1,n2,n3,n4,ns1,ns2,nn1,nn2,nexf,k1,k2,k3,p,vp,ap,t,w,e,
fr,fk,pk)
int n1,n2,n3,n4,ns1,ns2,nn1,nn2,nexf,k1,k2,k3;
double p[20][2],vp[20][2],ap[20][2];
double t[10],w[10],e[10],fr[20][2],fk[20][2],pk[10][2];
{
static double  fe[20][2],f[20][2],fi[20][2],ti[10];
double bb,e3,tan2,tan3,sgm1,sgm2,e2;
double si1,si2,si3,si4,si5,si6;
double p13x,p13y,ps13x,ps13y,pn13x,pn13y,pk13x,pk13y;
double ps24x,ps24y,pn24x,pn24y,pk14x,pk14y,pk24x,pk24y;
fiti(ns1,ns2,k1,k2,ap,e,fi,ti);
if(nexf!=0)
	{
	extf(p,vp,ap,t,w,e,nexf,fe);
	}
f[nn1][1]=-fr[nn1][1];
f[nn1][2]=-fr[nn1][2];
f[nn2][1]=-fr[nn2][1];
f[nn2][2]=-fr[nn2][2];
if(nexf==nn1)
	{
	f[nn1][1]=fe[nexf][1];
	f[nn1][2]=fe[nexf][2];
	}
	if(nexf==nn2)
	{
	f[nn2][1]=fe[nexf][1];
	f[nn2][2]=fe[nexf][2];
	}
bb=-((fi[ns2][2]+f[nn2][2])*sin(t[k2])+(fi[ns2][1]+f[nn2][1])
     *cos(t[k2]));
e3=fabs(cos(t[k3]));
if(e3<0.0001)
	{
	fk[k2][2]=0;
	fk[k2][1]=bb/cos(t[k2]);
	}
	else
	{
	tan3=sin(t[k3])/cos(t[k3]);
	fk[k2][2]=bb/(sin(t[k2])-tan3*cos(t[k2]));
	fk[k2][1]=-fk[k2][2]*tan3;
	}
	fk[k1][1]=-(fk[k2][1]+fi[ns2][1]+f[nn2][1]);
	fk[k1][2]=-(fk[k2][2]+fi[ns2][2]+f[nn2][2]);
	fr[n1][1]=fk[k1][1]-fi[ns1][1]-f[nn1][1];
	fr[n1][2]=fk[k1][2]-fi[ns1][2]-f[nn1][2];
	p13x=p[n1][1]-p[n3][1];
	p13y=p[n1][2]-p[n3][2];
	ps13x=p[ns1][1]-p[n3][1];
	ps13y=p[ns1][2]-p[n3][2];
	pn13x=p[nn1][1]-p[n3][1];
	pn13y=p[nn1][2]-p[n3][2];
	si1=p13x*fr[n1][2]-p13y*fr[n1][1];
	si2=ps13x*fi[ns1][2]-ps13y*fi[ns1][1];
	si3=pn13x*f[nn1][2]-pn13y*f[nn1][1];
	sgm1=si1+si2+si3+ti[k1];
	e2=fabs(cos(t[k2]));
	if(e2<0.0001)
	{
	pk13x=0;
	pk13y=-sgm1/fk[k1][1];
	}
	else
	{
	tan2=sin(t[k2])/cos(t[k2]);
	pk13x=sgm1/(fk[k1][2]-fk[k1][1]*tan2);
	pk13y=pk13x*tan2;
	}
	pk[k1][1]=p[n3][1]+pk13x;
	pk[k1][2]=p[n3][2]+pk13y;
	ps24x=p[ns2][1]-p[n4][1];
	ps24y=p[ns2][2]-p[n4][2];
	pn24x=p[nn2][1]-p[n4][1];
	pn24y=p[nn2][2]-p[n4][2];
	pk14x=pk[k1][1]-p[n4][1];
	pk14y=pk[k1][2]-p[n4][2];
	si4=ps24x*fi[ns2][2]-ps24y*fi[ns2][1];
	si5=pn24x*f[nn2][2]-pn24y*f[nn2][1];
	si6=pk14x*fk[k1][2]-pk14y*fk[k1][1];
	sgm2=-(si4+si5+si6+ti[k2]);
	if(e3<0.0001)
	{
	pk24x=0;
	pk24y=-sgm2/fk[k2][1];
	}
	else
	{
	pk24x=sgm2/(fk[k2][2]-fk[k2][1]*tan3);
	pk24y=pk24x*tan3;
	}
	pk[k2][1]=p[n4][1]+pk24x;
	pk[k2][2]=p[n4][2]+pk24y;
	fr[n2][1]=fk[k2][1];
	fr[n2][2]=fk[k2][2];
	p[n2][1]=pk[k2][1];
	p[n2][2]=pk[k2][2];
}
