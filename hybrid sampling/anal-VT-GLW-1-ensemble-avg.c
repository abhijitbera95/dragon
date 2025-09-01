// analysis of Simulation of Levy Walks, Major Version 1 
// by Kevin E Bassler,  Dec 28, 2022
//
// Program outputs the log-bined velocity distribution at intervals of 3 points per decade
//
//

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define NRANSI
#include "my_nrutil.h"
//#define SWAP(a,b) {temp=(a);(a)=(b);(b)=temp;}
double calcmean(long s, double v[]);
double calcstderr(long s, double v[], double mean);
double lambda(double alpha, double tsmin,double beta);
int main(int argc, char *argv[]){
  
//  long p, t, k;
//
  long i,j,k;

  long ensemblesize, ntimes, timeanal;
//  double *jtime, *jdur;
  double gamma,tsmin;
  double nu, eta;
  double prob;
  double net_prob;
  double t0;
  double lamb;
  double dum1, dum2, dum3, dum4, vel,velocity;
  double velmin, velmax;
  double t;
  double mv,mv2,avg,err;
  double log10velmin, log10velmax;
  double binstart, binend, bininit;
  double velrho, xbinmid, xbinstart, xbinend;

  long bin,binsperdecade, nbins, decades;
  unsigned long *velhisto;
  double **V, **V2;
/*
  double jumptime, jumpstarttime, jumpendtime;
  double jumpvelocity;
  char outputname[100];
  char inputname[100];
*/
  FILE *infile, *outfile,*outfile1, *outfile2, *outfile3;
  V = dmatrix(0,ntimes-1,1,ensemblesize);
  V2 = dmatrix(0,ntimes-1,1,ensemblesize);

  if (argc == 13){
    ensemblesize = atol(argv[1]);
    ntimes = atol(argv[2]);
    gamma = atof(argv[3]);		// power of waiting time distribution
    tsmin = atof(argv[4]);
    nu = atof(argv[5]);		// power of 
    eta = atof(argv[6]);
    prob = atof(argv[7]);
    t0 = atof(argv[8]);		// power of 
    binsperdecade = atol(argv[9]);
    timeanal = atol(argv[10]);
  } else {
    fprintf(stderr,"\n Initialization error:\n");
    fprintf(stderr,"Usage: anal-VT-GLW.x ensemblesize ntimes nu eta binsperdecade timeanalyzed inputfile outputfile \n");
/*
     fprintf(stderr,"where: \n");
    fprintf(stderr,"      ensemblesize = number of stochastic processes simulated (positive integer) \n");
    fprintf(stderr,"      gamma = waiting time distribution tails ~ t^(-1-gamma) (0 < alpha < 2) \n");
    fprintf(stderr,"      ts0 = scale parameter for waiting time (posative real number) \n");
    fprintf(stderr,"      dt = size of time steps (positive real number) \n");
    fprintf(stderr,"      tinc = number of increments (positive integer) \n");
    fprintf(stderr,"      seed = random number seed (large negative integer) \n");
    fprintf(stderr,"      outputrootname = root name for output files (string) \n");
*/
    return 1;
  }
  outfile1 = fopen("v_avg.txt","w");
  outfile2 = fopen("v2_avg.txt","w");
  outfile3 = fopen("test.txt","w");

//  binsperdecade = 10;

/*
  strcpy(veloutput,argv[7]);
  strcat(veloutput,"-vel.d");

  ndatapts = 3*log10(tinc);

  jtime = dvector(0,tinc);
  jdur = dvector(0,tinc);
*/
  fprintf(stderr,"%.14le \n",prob);
  lamb=lambda(gamma,tsmin,t0);
  fprintf(stderr,"%.14le \n",t0);
  fprintf(stderr,"%.14le \n",lamb);
  net_prob=(1-prob+(prob/lamb));
  fprintf(stderr,"%.14le \n",net_prob);
  V = dmatrix(0,ntimes-1,1,ensemblesize);
  V2 = dmatrix(0,ntimes-1,1,ensemblesize);
  infile = fopen(argv[11],"r");
  for (i=0; i<ntimes; ++i) {
    fscanf(infile,"%lf %lf %lf %lf ",&dum1,&dum2,&dum3,&dum4);
    fprintf(stderr,"jumptime = %.14le, jumpduration = %.14le,l = %.14le,m = %.14le\n",dum1,dum2,dum3,dum4);
    if (i==timeanal) {
      fprintf(stderr,"jumptime = %.14le, jumpduration = %.14le,l = %.14le,m = %.14le\n",dum1,dum2,dum3,dum4);
      vel = eta*pow(dum1,nu-eta)*pow(dum2,eta-1.0)*pow((net_prob),-dum3)*pow((1-prob),-dum4);
//      fprintf(stderr,"%.14le %.14le %.14le \n",dum1,dum2,vel);
    }
    
  }
  velmin = vel;
  velmax = vel;
  for (j=1; j<=ensemblesize; ++j){
    for (i=0; i<ntimes; ++i) {
      fscanf(infile,"%lf %lf %lf %lf ",&dum1,&dum2,&dum3,&dum4);
      velocity = eta*pow(dum1,nu-eta)*pow(dum2,eta-1.0)*pow((net_prob),-dum3)*pow((1-prob),-dum4);
      //fprintf(outfile3,"%.14le\t%.14le\t%.14le\t%.14le\n",dum3,pow((net_prob),-dum3),dum4,pow((1-prob),-dum4));
      fprintf(outfile3,"%.14le %.14le %.14le %.14le %.14le \n",dum1,dum2,dum3,dum4,velocity);
      //fprintf(stderr,"%.14le %.14le %.14le %.14le %.14le \n",dum1,dum2,dum3,dum4,velocity);
      V[i][j]=velocity;
      //fprintf(stderr,"%.14le\n",V[i][j]);
      V2[i][j]=velocity*velocity;
      if (i==timeanal) {
        vel = eta*pow(dum1,nu-eta)*pow(dum2,eta-1.0)*pow((net_prob),-dum3)*pow((1-prob),-dum4);
//        fprintf(stderr,"%.14le %.14le %.14le \n",dum1,dum2,vel);
	if (vel < velmin) velmin = vel;
	if (vel > velmax) velmax = vel;
      }
    }
  }
  fclose(infile);
  for (i=0; i<ntimes; ++i){
    t = pow(10.0,(i+1)/3.0);
    fprintf(outfile1,"%.14le\t%.14le",t,calcmean(ensemblesize,V[i]));
    //fprintf(stderr,"%.14le\n",calcmean(ensemblesize,V[i]));
    fprintf(outfile1,"\n");
    fprintf(outfile2,"%.14le\t%.14le",t,calcmean(ensemblesize,V2[i]));
    fprintf(outfile2,"\n");
  }
  fclose(infile);
  
  fprintf(stderr,"velmin = %.14le, velmax = %.14le \n",velmin,velmax);
  fprintf(stderr,"log_10(velmin) = %.14le, log_10(velmax) = %.14le \n",log10(velmin),log10(velmax));
  fprintf(stderr,"floor(log_10(velmin)) = %lf, ceil(log_10(velmax)) = %lf \n",floor(log10(velmin)),ceil(log10(velmax)));

  decades = ceil(log10(velmax))-floor(log10(velmin));
  fprintf(stderr,"decades = %ld \n",decades);

  nbins = decades*binsperdecade;
  velhisto = lvector(0,nbins);
  for (i=0; i <= nbins; ++i) velhisto[i] = 0;
  binstart = floor(log10(velmin)) - 0.5/binsperdecade;
  binend = ceil(log10(velmax)) + 0.5/binsperdecade;

  infile = fopen(argv[11],"r");
  for (j=0; j<ensemblesize; ++j){
    for (i=0; i<ntimes; ++i) {
      fscanf(infile,"%lf %lf %lf %lf ",&dum1,&dum2,&dum3,&dum4);
      if (i==timeanal) {
        vel = eta*pow(dum1,nu-eta)*pow(dum2,eta-1.0)*pow((net_prob),-dum3)*pow((1-prob),-dum4);
//        fprintf(stderr,"%.14le %.14le %.14le \n",dum1,dum2,vel);
      }
    } 
    bin = (long) ( (nbins+1)*( (log10(vel) - binstart)/(binend-binstart) ) ); 
    ++velhisto[bin];
  }
  fclose(infile);
  outfile = fopen(argv[12],"w");
  bininit = floor(log10(velmin));
  for (bin=0; bin <= nbins; ++bin) {
    if (velhisto[bin] != 0) {
      xbinmid = pow(10.0,bininit+(1.0*bin)/binsperdecade);
      xbinstart = pow(10.0,bininit+(1.0*(bin-0.5))/binsperdecade);
      xbinend = pow(10.0,bininit+(1.0*(bin+0.5))/binsperdecade);
      velrho = (((double) velhisto[bin])/ensemblesize)/(xbinend-xbinstart);
      fprintf(outfile,"%.10le, %.10le \n",xbinmid,velrho);
    }
  }
  fclose(outfile);
  fclose(outfile1);
  fclose(outfile2);
  free_dmatrix(V,0,ntimes-1,1,ensemblesize);
  free_dmatrix(V2,0,ntimes-1,1,ensemblesize);
  free_lvector(velhisto,0,nbins);
/*
  free_dvector(jtime,0,tinc);
  free_dvector(jdur,0,tinc);
*/
  return 0;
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
double lambda(double alpha, double tsmin,double beta)
{
  double u;
  u=(beta/tsmin);
  return (pow(u,-alpha));

}