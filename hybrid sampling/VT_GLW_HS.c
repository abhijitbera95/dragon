#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NRANSI
#include "my_nrutil.h"
#define SWAP(a,b) {temp=(a);(a)=(b);(b)=temp;}

float ran2(long *idum);
double dpran2B(long *idum);
double dpgasdev(long *idum);
double powlawdevd(long *idum, double alpha, double tsmin);
double lambda(double alpha, double tsmin,double beta);
double powlawdevdrev(long *idum1,long *idum2, double alpha,double beta,double lambda, double tsmin);
double calcW(long t, long tdelay, double v[]);
double calcmean(long s, double v[]);
double calcstderr(long s, double v[], double mean);

int main(int argc, char *argv[]){
  
  long p, t, k,l,m;
  long seed1,seed2;
  long ndatapts;
//  int ddd, dir;

  long ensemblesize, tinc;
  double dt;
  double *jtime, *jdur;
  double *largejump,*smalljump;
//  double *delta, *X, *Y, *Z, *vel;
//  double **DX2, **DY, **DZ, **DW;
  double prob,a;
  double net_prob;
  double t0;
  double lamb; 
  double gamma, tsmin;
  double jumptime, jumpstarttime, jumpendtime;
//  double position, jumpstartposition, jumpendposition, incstartposition;
  double jumpvelocity;
//  double sqrdt, nsigma;
//  double W;	
//  double mX2, mY, mZ, mW;
//  double STDERRmX2, STDERRmY, STDERRmZ, STDERRmW;
//  double avg, err;
  char outputrootname[100];
//  char mX2output[100], mYoutput[100], mZoutput[100], mWoutput[100];
  char veloutput[100];
  FILE *outfile5,*outfile1, *outfile2;;

  if (argc == 11){
    ensemblesize = atol(argv[1]);
    gamma = atof(argv[2]);		// power of waiting time distribution
    tsmin = atof(argv[3]);		// minimum waiting time
    dt = atof(argv[4]);
    tinc = atol(argv[5]);
    seed1 = atol(argv[6]);
    seed2 = atol(argv[7]);
    prob = atof(argv[8]);
    t0 = atof(argv[9]);
  } else {
    fprintf(stderr,"\n Initialization error:\n");
    fprintf(stderr,"Usage: VT-GLW.x ensemblesize gamma ts0 dt tinc seed outputrootname \n");
    fprintf(stderr,"where: \n");
    fprintf(stderr,"      ensemblesize = number of stochastic processes simulated (positive integer) \n");
    fprintf(stderr,"      gamma = waiting time distribution tails ~ t^(-1-gamma) (0 < alpha < 2) \n");
    fprintf(stderr,"      ts0 = scale parameter for waiting time (posative real number) \n");
    fprintf(stderr,"      dt = size of time steps (positive real number) \n");
    fprintf(stderr,"      tinc = number of increments (positive integer) \n");
    fprintf(stderr,"      seed = random number seed (large negative integer) \n");
    fprintf(stderr,"      seed = random number seed (large negative integer) \n");
    fprintf(stderr,"      outputrootname = root name for output files (string) \n");
    return 1;
  }
  strcpy(veloutput,argv[10]);
  strcat(veloutput,"-vel.d");

  ndatapts = 3*log10(tinc);

  jtime = dvector(0,tinc);
  jdur = dvector(0,tinc);
  largejump=dvector(0,tinc);
  smalljump=dvector(0,tinc);

  outfile5 = fopen(veloutput,"w");
  outfile1=fopen("random_number.txt","w");
  fprintf(stderr,"%.14le \n",prob);
  lamb=lambda(gamma,tsmin,t0);
  fprintf(stderr,"%.14le \n",t0);
  fprintf(stderr,"%.14le \n",lamb);
  net_prob=(1-prob+(prob/lamb));
  fprintf(stderr,"%.14le \n",net_prob);
  for (p=1; p<=1000000; ++p){
    a=powlawdevdrev(&seed1,&seed2,gamma,prob,lamb,tsmin);;
    fprintf(outfile1,"%.14le\n",a);
  }
//  sqrdt = sqrt(dt);
  for (p=1; p<=ensemblesize; ++p) {
    jumpendtime = 0.0;
    t = 0;
    do {
      jumpstarttime = jumpendtime;
      jumptime = powlawdevdrev(&seed1,&seed2,gamma,prob,lamb,tsmin);
      jumpendtime = jumpstarttime + jumptime;
      if(jumptime>t0)
        //{l=l+1;}
        {l=1;m=0;}
      else
        //{m=m+1;}
        {l=0;m=1;}
      while(((t+1.0)*dt < jumpendtime)&&(t<tinc)){
	jtime[t+1] = jumptime;
	jdur[t+1] = (t+1.0)*dt - jumpstarttime;
    largejump[t+1]=l;
    smalljump[t+1]=m;
	++t;
      }
    } while(t<tinc);

    for (k=0; k<=ndatapts-1; ++k){
      t = pow(10.0,(k+1)/3.0);
      fprintf(outfile5,"%.14le %.14le %.14le %.14le ",jtime[t],jdur[t],largejump[t],smalljump[t]);
      //fprintf(stderr,"%.14le %.14le ",jtime[t],jdur[t]);
    }
    fprintf(outfile5,"\n");

  }
  fclose(outfile5);
  fclose(outfile1);
  free_dvector(jtime,0,tinc);
  free_dvector(jdur,0,tinc);
  free_dvector(largejump,0,tinc-1);
  free_dvector(smalljump,0,tinc-1);

  return 0;
}

double calcW(long t, long tdelay, double v[])     // Calculate the TAMSD 
{
  double MSD;
  long s;
 
  MSD = 0.0;

  for (s=0; s<t-tdelay; ++s){
    MSD += (v[s+tdelay] - v[s])*(v[s+tdelay] - v[s]);
  }

  return MSD/(t-tdelay);
}

double calcmean(long s, double v[])
{
  long t;
  double mean;

  mean = 0.0;
  for (t=1; t<=s; ++t) mean += v[t];

  return mean/s;
}

double calcstderr(long s, double v[], double mean)
{
  long t;
  double var;

  var = 0.0;
  for (t=1; t<=s; ++t) var += (v[t]-mean)*(v[t]-mean);
  var /= 1.0*s;

  return sqrt(var/(s-1.0));
}

void hpsortd(unsigned long n, double ra[])
{
	unsigned long i,ir,j,l;
	double rra;

	if (n < 2) return;
	l=(n >> 1)+1;
	ir=n;
	for (;;) {
		if (l > 1) {
			rra=ra[--l];
		} else {
			rra=ra[ir];
			ra[ir]=ra[1];
			if (--ir == 1) {
				ra[1]=rra;
				break;
			}
		}
		i=l;
		j=l+l;
		while (j <= ir) {
			if (j < ir && ra[j] < ra[j+1]) j++;
			if (rra < ra[j]) {
				ra[i]=ra[j];
				i=j;
				j <<= 1;
			} else j=ir+1;
		}
		ra[i]=rra;
	}
}


double dpgasdev(long *idum)
{
	double dpran2B(long *idum);
	static int iset=0;
	static double gset;
	double fac,rsq,v1,v2;

	if  (iset == 0) {
		do {
			v1=2.0*dpran2B(idum)-1.0;
			v2=2.0*dpran2B(idum)-1.0;
			rsq=v1*v1+v2*v2;
		} while (rsq >= 1.0 || rsq == 0.0);
		fac=sqrt(-2.0*log(rsq)/rsq);
		gset=v1*fac;
		iset=1;
		return v2*fac;
	} else {
		iset=0;
		return gset;
	}
}

double powlawdevd(long *idum, double alpha, double tsmin)
{
	double dpran2B(long *idum);
	double u;

	u = dpran2B(idum);

	return tsmin*pow(1.0-u,1.0/alpha);
}

double powlawdevdrev(long *idum1,long *idum2, double alpha,double beta,double lambda, double tsmin)
{
	double dpran2B(long *idum1);
    double dpran2B(long *idum2);
	double u;
    double v;

	u = dpran2B(idum1);
    v = dpran2B(idum2);
    if  (u>beta) {
        return tsmin*(pow(1.0-v,-1.0/alpha));
    }
    else {
        return tsmin*(pow(lambda*(1.0-v),-1.0/alpha));
    }
//  return tsmin*(pow(1.0-u,-1.0/alpha)-1.0);
//  return tsmin*(pow(1.0-u,-1.0/alpha));
}
double lambda(double alpha, double tsmin,double beta)
{
  double u;
  u=(beta/tsmin);
  return (pow(u,-alpha));

}