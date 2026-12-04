#include <iostream> // For input/output
#include <fstream> // For file input/output
#include <string>  // For strcpy
#include <time.h>  // For time
#include <stdlib.h>  // For toupper and tolower
#include <math.h>
#include <boost/math/special_functions/binomial.hpp>
#include <boost/random/linear_congruential.hpp>
#include <boost/random/uniform_real.hpp>
#include <boost/random/variate_generator.hpp>
#include <boost/random/mersenne_twister.hpp>
#include <vector>
#include <list>
#include <Lineages.h>
#include <rec_events.h>




using namespace std;
using namespace boost::math;

    boost::minstd_rand gen(static_cast<unsigned int>(std::time(0)));
    boost::uniform_real<> uni_d(0,1);
    boost::variate_generator<boost::minstd_rand, boost::uniform_real<> >
    uniform(gen, uni_d);

inline double min(double a,double b) { return (a < b) ? a : b; }

inline double max(double a, double b) { return (a < b) ? b : a; }




double getCoalTime(double x,vector<double> mrca,vector<double> pos)             // returns coalescence time at a given position
{
       x=max(x,0);

       for (int i=0;i<mrca.size();i++)
       {
           if(pos[i]>x) return(mrca[i-1]);
           
           }
           return(mrca.back());
}


 

int main()

{
  RecEvents double_recs;
  rec_event dr;
  
  Lineages l1,l2;
  int lin;
  int i;
  double x = 0;
	
 double age1=0;
 double age2=0;

 vector<double> mrca_age;
 vector<double> pos;
 double wait_time=0;
 double time = 0;
 double delta_x=0;
 
 //parameters of model are specified here:
 
 double d_r_length = 0.3;
 // size of gene flux events
 
 double rho = 5000;                                                             
 // rho = 4 N r
 
  int n_runs = 100;
 // number of replicates
  
 double r_het = 0.0002;
 // fraction of recombination events that are gene flux events
 
 double rec_time = 0;
 

 double r_v;                                                                    
 double event;                                                                  
 // 0 = ordinary rec event, 1 = double rec event, 2 = gene conversion

 double t=0;
 double rate=0;
 
 vector<double>::iterator it;
 vector<char>::iterator it_c;
 
 double mrca = 0;
 double mrca1 = 0;
 char c,c1;
 
 int ii=0;
 double r_1,r_2;
 

 
 r_2 = rho * r_het;	
	
 stringstream ss;
ss <<"output.txt"; 
ofstream fout( ss.str().c_str(),ios::out|ios::app); 


for(ii = 0;ii< n_runs;ii++) 
{


        l1.Clear();
        l2.Clear();
        x=0;t=0;

        //initialize - lineage 1 is standard
        c='S';
        //if(uniform()<0.5) c='I';                                                     // uncomment this if S or I should be assigned randomly to lineage 1
        l1.addEvent(0,c);


        // lineage 2 is inverted:
        c='I';

        //if(uniform()<0.5) c='S';
        l2.addEvent(0,c);                                                              // uncomment this if S or I should be assigned randomly to each lineage 2

 
 
	mrca = 0;
	time = 0;
	x = 0.0001;
        // starting point of algorithm

	while (mrca== 0) {		// in this loop coalescence of the first site is performed - we go backwards in time, the context changes due to dr events
		rate = min(min(d_r_length,x),1-x);
		rate=rate/(1-d_r_length);
		rate = r_2*rate;
                
		if (l1.getContext(time)==l2.getContext(time)) {
			event = uniform();
			wait_time = -log(1-event);		// time until next event: dr, or coalescence 
			wait_time = wait_time/(2+rate);
			time=time+wait_time;
			
			event = uniform();
			
			if
				(event < 2/(2+rate)) {         // if event is coalesence 
				mrca=time;
				
			}
			
			else {					// if event is double rec
				c='S';
				c1=c;
				if(l1.getContext(time)=='S') c='I';
				if (uniform()<0.5) { l1.addEvent(time,c); lin=1;}			
				else {l2.addEvent(time,c); lin=2;}
				if (c=='S') c1='I';
				double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,lin); 
				
			
				
			}
		}
		else {				// if coalesence is not possible: SI
			wait_time = -log(1-uniform())/rate;
			time+=wait_time;
			if (uniform()<0.5) {
				lin=1;
				c='S';
				c1=c;
				if (l1.getContext(time)=='S') c='I';
				l1.addEvent(time,c);
				if (c=='S') c1='I';
				double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,lin);
					
			}
			else {
				lin=2;
				c='S';
				c1=c;
				if (l2.getContext(time)=='S') c='I';
				l2.addEvent(time,c);
				if (c=='S') c1='I';
				double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,lin);
			}

		}
	}
	
	
	age1=mrca;
	age2=mrca;
	
	
        while (x<(1-d_r_length)) {    // loop with ordinary recombination events at locations [0,1-d_r_length[
		

		mrca_age.push_back(mrca);
		pos.push_back(x);
	
		
		r_1 =  (rho) * mrca;
		
		delta_x = - log(1-uniform())/(r_1);
		
		x+=delta_x;
		
		if(x>(1-d_r_length)) break;
		
		if (x>1) {
			x=0.99999;
		}
	
		//check if second part of an 'earlier' double rec event has to performed
		
		dr = double_recs.getNextEvent(x);
		
		
		if(dr.position<x && dr.time<mrca){   //update path if time>mrca
			
			
			lin = dr.lineage;
			rec_time = dr.time;
			
			
			delta_x = dr.position - (x - delta_x);
			x=dr.position;
			
			if(lin==1){
				l1.eraseEvents(rec_time-0.0000000000000001); 
				if(l1.getContext(rec_time)!=dr.context) l1.addEvent(rec_time,dr.context); //cout << endl <<"change of context in 1";}
				double_recs.Update(rec_time,1);
				age1 = rec_time;
			}
			if(lin==2){
				l2.eraseEvents(rec_time-0.0000000000000001); 
				if(l2.getContext(rec_time)!=dr.context) l2.addEvent(rec_time,dr.context); //cout << endl <<"change of context in 2";}
				double_recs.Update(rec_time,2);
				age2 = rec_time;
			}
		} 
		
		else if(dr.position<x && dr.time>mrca){
			
			
			delta_x = dr.position - (x - delta_x);
			x=dr.position;
			
			if(lin==1){
				l1.eraseEvents(rec_time-0.0000000000000001); 
				if(l1.getContext(rec_time)!=dr.context) l1.addEvent(rec_time,dr.context); //cout << endl <<"change of context in 1";}
				double_recs.Update(rec_time,1);
				age1 = rec_time;
			}
			if(lin==2){
				l2.eraseEvents(rec_time-0.0000000000000001); 
				if(l2.getContext(rec_time)!=dr.context) l2.addEvent(rec_time,dr.context); //cout << endl <<"change of context in 2";}
				double_recs.Update(rec_time,2);
				age2 = rec_time;
			}
			r_v = uniform();
			rec_time = uniform()*2*mrca;
			lin=1;
			if(rec_time>mrca) {lin = 2; rec_time -= mrca;}
			
			if(lin == 1) {
				double_recs.Update(rec_time,1);
				l1.eraseEvents(rec_time-0.0000000000000001);
				age1=rec_time;
				
			}
			if(lin == 2) {
				double_recs.Update(rec_time,2);
				l2.eraseEvents(rec_time-0.0000000000000001);
				age2=rec_time;
				
			}
		}
		
		
		// ordinary recombination
		
		else { 
			r_v = uniform();
			rec_time = uniform()*2*mrca;
			lin=1;
			if(rec_time>mrca) {lin = 2; rec_time -= mrca;}
			
			if(lin == 1) {
				double_recs.Update(rec_time,1);
				l1.eraseEvents(rec_time-0.0000000000000001);
				age1=rec_time;
				
			}
			if(lin == 2) {
				double_recs.Update(rec_time,2);
				l2.eraseEvents(rec_time-0.0000000000000001);
				age2=rec_time;
				
			}
		}
		
		rate = min(min(d_r_length,x),1-x);
		
		mrca1 = mrca;
		mrca = 0;
		time = rec_time;
		
		//coalescence 
		while (mrca == 0) {   
			
			if (lin == 1) {
				
				while (time<age2&&mrca==0) { //double rec only in lineage 1
					
					//if cooalescence possible
					if (l1.getContext(time)==l2.getContext(time)) {
						
						wait_time = -log(1-uniform())/(2+r_2*rate/(1-d_r_length)*0.5);		// time until next event: dr, or coalescence - needs to be calculated
						time=time+wait_time;
						
						if(time<min(age2,l2.getNextTime(time-wait_time))) 
						{
							event = uniform();
							
							if (event < (2/(2+r_2*rate/(1-d_r_length)*0.5))) {         // if event is coalesence  
								mrca=time;								
							        age1=mrca;
							}
							
							else {					// if event is double rec
								c='S';
								c1=c;
								if(l1.getContext(time)=='S') c='I';
								l1.addEvent(time,c); 			
								if (c=='S') c1='I';
								double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,lin); 
								
								
							}
						}
						// else: continue at next event
						else {
							time = min(l2.getNextTime(time-wait_time),age2);  
							
						}
					}
					
					// if coalesence is not possible: SI
					else {		
						
						wait_time = -log(1-uniform())/(r_2*rate/(1-d_r_length)*0.5);
						
						//if no other event before this event
						
						if ((time+wait_time) < min(l2.getNextTime(time),age2)) {
							
							time+=wait_time;
							c='S';
							c1=c;
							if (l1.getContext(time)=='S') c='I';
							l1.addEvent(time,c);
							if (c=='S') c1='I';
							double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,1);
							
						}
						
						//else continue at next event
						else {
							time = min(l2.getNextTime(time),age2);
						}
						
					}
					
				}
			}
			
			else {   
				
				while (time<age1&&mrca==0) { 
					
					//if cooalescence possible
					if (l1.getContext(time)==l2.getContext(time)) {
						
						wait_time = -log(1-uniform())/(2+r_2*rate/(1-d_r_length)*0.5);		// time until next event: dr, or coalescence - needs to be calculated
						time=time+wait_time;
						// no other event before this event
						if(time<min(l1.getNextTime(time-wait_time),age1)) 
						{
							event = uniform();
							
							if (event < (2/(2+r_2*rate/(1-d_r_length)*0.5))) {         // if event is coalesence  
								mrca=time;
								age2=mrca;
								
							}
							
							else {					// if event is double rec
								c='S';
								c1=c;
								if(l2.getContext(time)=='S') c='I';
								l2.addEvent(time,c); 			
								if (c=='S') c1='I';
								double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,2); 
								
								
							}
						}
						// else: continue at next event
						else {
							time = min(l1.getNextTime(time-wait_time),age1);  
							
						}
					}
					
					// if coalesence is not possible: SI
					else {		
						
						wait_time = -log(1-uniform())/(r_2*rate/(1-d_r_length)*0.5);
						
						//if no other event before this event
						
						if (time+wait_time < min(l1.getNextTime(time),age1)) {
							
							time+=wait_time;
							c='S';
							c1=c;
							if (l2.getContext(time)=='S') c='I';
							l2.addEvent(time,c);
							if (c=='S') c1='I';
							double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,2);
							
						}
						
						//else continue at next event
						else {
							time = min(l1.getNextTime(time),age1);
						}
						
					}
					
				}
				
			}
                        
			// dre in both lineages
			if (mrca==0)  
			{
				
				if (l1.getContext(time)==l2.getContext(time)) {
					
					wait_time = -log(1-uniform())/(2+r_2*rate/(1-d_r_length));		// time until next event: dr, or coalescence 
					time=time+wait_time;
					if(time<min(l1.getNextTime(time-wait_time),l2.getNextTime(time-wait_time)))
					{
						event = uniform();
						
						if (event < (2/(2+r_2*rate/(1-d_r_length)))) {         // if event is coalesence 
							
							mrca=time;
							
						
							age1 = mrca;
							age2 = mrca;
						}
						
						
						else {					// if event is double rec
							c='S';
							c1=c;
							if(l1.getContext(time)=='S') c='I';
							if (uniform()<0.5) { l1.addEvent(time,c); lin=1;}			
							else {l2.addEvent(time,c); lin=2;}
							if (c=='S') c1='I';
							double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,lin); 
							
							
							
						}
					}
					
					else {
						time=min(l1.getNextTime(time-wait_time),l2.getNextTime(time-wait_time));
					}
				}
				
				else {				// if coalesence is not possible: SI
					
					wait_time = -log(1-uniform())/(r_2*rate/(1-d_r_length));
					time = time + wait_time;
					
					if(time<min(l1.getNextTime(time-wait_time),l2.getNextTime(time-wait_time))) {
						
						if (uniform()<0.5) {
							
							lin=1;
							c='S';
							c1=c;
							if (l1.getContext(time)=='S') c='I';
							l1.addEvent(time,c);
							if (c=='S') c1='I';
							double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,lin);
							
							
							
							
							
						}
						else {
							lin=2;
							
							c='S';
							c1=c;
							if (l2.getContext(time)=='S') c='I';
							l2.addEvent(time,c);
							if (c=='S') c1='I';
							double_recs.addEvent(x+d_r_length - min(x,d_r_length)*uniform(),time,c1,lin);
							
						}
						
						
					}
					else {
						time=min(l1.getNextTime(time-wait_time),l2.getNextTime(time-wait_time));
					}
					
					
				}
			}
		}
		
		
	}
	
	x=(1-d_r_length);
	
	while (x<0.999) {    // loop with standard recombination events
		
		
		mrca_age.push_back(mrca);
		pos.push_back(x);
	
		
		r_1 =  (rho) * mrca;
		
		delta_x = - log(1-uniform())/(r_1);
		
		x+=delta_x;
		
		
		if (x>1) {
			x=0.99999;
		}
		
		//check if second part of an 'earlier' double rec event has to be performed
		
		dr = double_recs.getNextEvent(x);
		
		
		if(dr.position<x && dr.time<mrca){   //update path if time>mrca
			
			lin = dr.lineage;
			rec_time = dr.time;
			
			
			delta_x = dr.position - (x - delta_x);
			x=dr.position;
			
			if(lin==1){
				l1.eraseEvents(rec_time-0.0000000000000001); 
				if(l1.getContext(rec_time)!=dr.context) l1.addEvent(rec_time,dr.context); //cout << endl <<"change of context in 1";}
				double_recs.Update(rec_time,1);
				age1 = rec_time;
			}
			if(lin==2){
				l2.eraseEvents(rec_time-0.0000000000000001); 
				if(l2.getContext(rec_time)!=dr.context) l2.addEvent(rec_time,dr.context); //cout << endl <<"change of context in 2";}
				double_recs.Update(rec_time,2);
				age2 = rec_time;
			}
		} 
		
		else if(dr.position<x && dr.time>mrca){
			
			
			delta_x = dr.position - (x - delta_x);
			x=dr.position;
			
			if(lin==1){
				l1.eraseEvents(rec_time-0.0000000000000001); 
				if(l1.getContext(rec_time)!=dr.context) l1.addEvent(rec_time,dr.context); //cout << endl <<"change of context in 1";}
				double_recs.Update(rec_time,1);
				age1 = rec_time;
			}
			if(lin==2){
				l2.eraseEvents(rec_time-0.0000000000000001); 
				if(l2.getContext(rec_time)!=dr.context) l2.addEvent(rec_time,dr.context); //cout << endl <<"change of context in 2";}
				double_recs.Update(rec_time,2);
				age2 = rec_time;
			}
			r_v = uniform();
			rec_time = uniform()*2*mrca;
			lin=1;
			if(rec_time>mrca) {lin = 2; rec_time -= mrca;}
			
			if(lin == 1) {
				double_recs.Update(rec_time,1);
				l1.eraseEvents(rec_time-0.0000000000000001);
				age1=rec_time;
				
			}
			if(lin == 2) {
				double_recs.Update(rec_time,2);
				l2.eraseEvents(rec_time-0.0000000000000001);
				age2=rec_time;
				
			}
		}
		
		
		// standard recombination 
		
		else { 
			r_v = uniform();
			rec_time = uniform()*2*mrca;
			lin=1;
			if(rec_time>mrca) {lin = 2; rec_time -= mrca;}
			
			if(lin == 1) {
				double_recs.Update(rec_time,1);
				l1.eraseEvents(rec_time-0.0000000000000001);
				age1=rec_time;
				
			}
			if(lin == 2) {
				double_recs.Update(rec_time,2);
				l2.eraseEvents(rec_time-0.0000000000000001);
				age2=rec_time;
				
			}
		}
		
		rate = min(min(d_r_length,x),1-x);

		mrca1 = mrca;
		mrca = 0;
		time = rec_time;
		
		//coalescence 
		while (mrca == 0) {   
			
			if (lin == 1) {
							
				while (time<age2&&mrca==0) { //double rec only in lineage 1
					
					//if cooalescence possible
					if (l1.getContext(time)==l2.getContext(time)) {
						
						wait_time = -log(1-uniform())/(2+r_2*rate/(1-d_r_length)*0.5);		// time until next event: dr, or coalescence - needs to be calculated
						time=time+wait_time;
						// no other event before this event
						if(time<min(age2,l2.getNextTime(time-wait_time))) 
						{
							event = uniform();
							
							if (event < (2/(2+r_2*rate/(1-d_r_length)*0.5))) {         // if event is coalesence  
								mrca=time;								
                                                                age1=mrca;
							}
							
							else {					// if event is double rec
								c='S';
								c1=c;
								if(l1.getContext(time)=='S') c='I';
								l1.addEvent(time,c); 			
								if (c=='S') c1='I';
								double_recs.addEvent(x+min(1-x,d_r_length)*uniform(),time,c1,lin); 
								
								
							}
						}
						// else: continue at next event
						else {
							time = min(l2.getNextTime(time-wait_time),age2);  
							
						}
					}
					
					// if coalesence is not possible: SI
					else {		
						
						wait_time = -log(1-uniform())/(r_2*rate/(1-d_r_length)*0.5);
						
						//if no other event before this event
						
						if ((time+wait_time) < min(l2.getNextTime(time),age2)) {
							
							time+=wait_time;
							c='S';
							c1=c;
							if (l1.getContext(time)=='S') c='I';
							l1.addEvent(time,c);
							if (c=='S') c1='I';
							double_recs.addEvent(x+min(1-x,d_r_length)*uniform(),time,c1,1);
							
						}
						
						//else continue at next event
						else {
							time = min(l2.getNextTime(time),age2);
						}
						
					}
					
				}
			}
			
			else {    
				while (time<age1&&mrca==0) { //double rec only in lineage 2
					
					//if cooalescence possible
					if (l1.getContext(time)==l2.getContext(time)) {
						
						wait_time = -log(1-uniform())/(2+r_2*rate/(1-d_r_length)*0.5);		// time until next event: dr, or coalescence - needs to be calculated
						time=time+wait_time;
						// no other event before this event
						if(time<min(l1.getNextTime(time-wait_time),age1)) 
						{
							event = uniform();
							
							if (event < (2/(2+r_2*rate/(1-d_r_length)*0.5))) {         // if event is coalesence  
								mrca=time;
								age2=mrca;
								
							}
							
							else {					// if event is double rec
								c='S';
								c1=c;
								if(l2.getContext(time)=='S') c='I';
								l2.addEvent(time,c); 			
								if (c=='S') c1='I';
								double_recs.addEvent(x+min(1-x,d_r_length)*uniform(),time,c1,2); 
								
								
							}
						}
						// else: continue at next event
						else {
							time = min(l1.getNextTime(time-wait_time),age1);  
							
						}
					}
					
					
					else {		
						
						wait_time = -log(1-uniform())/(r_2*rate/(1-d_r_length)*0.5);
						
						//if no other event before this event
						
						if (time+wait_time < min(l1.getNextTime(time),age1)) {
							
							time+=wait_time;
							c='S';
							c1=c;
							if (l2.getContext(time)=='S') c='I';
							l2.addEvent(time,c);
							if (c=='S') c1='I';
							double_recs.addEvent(x+min(1-x,d_r_length)*uniform(),time,c1,2);
							
						}
						
						//else continue at next event
						else {
							time = min(l1.getNextTime(time),age1);
						}
						
					}
					
				}
				
			}  
                        
			// dre in both lineages
			if (mrca==0)  
			{
				
				if (l1.getContext(time)==l2.getContext(time)) {
					
					wait_time = -log(1-uniform())/(2+r_2*rate/(1-d_r_length));		// time until next event: dr, or coalescence 
					time=time+wait_time;
					if(time<min(l1.getNextTime(time-wait_time),l2.getNextTime(time-wait_time)))
					{
						event = uniform();
						
						if (event < (2/(2+r_2*rate/(1-d_r_length)))) {         // if event is coalesence 
							
							mrca=time;
		
							age1 = mrca;
							age2 = mrca;
						}
						
						
						else {					    // if event is double rec
							c='S';
							c1=c;
							if(l1.getContext(time)=='S') c='I';
							if (uniform()<0.5) { l1.addEvent(time,c); lin=1;}			
							else {l2.addEvent(time,c); lin=2;}
							if (c=='S') c1='I';
							double_recs.addEvent(x+min(1-x,d_r_length)*uniform(),time,c1,lin); 
							
							
							
						}
					}
					
					else {
						time=min(l1.getNextTime(time-wait_time),l2.getNextTime(time-wait_time));
					}
				}
				
				else {				
					
					wait_time = -log(1-uniform())/(r_2*rate/(1-d_r_length));
					time = time + wait_time;
					
					if(time<min(l1.getNextTime(time-wait_time),l2.getNextTime(time-wait_time))) {
						
						if (uniform()<0.5) {
							
							lin=1;
							c='S';
							c1=c;
							if (l1.getContext(time)=='S') c='I';
							l1.addEvent(time,c);
							if (c=='S') c1='I';
							double_recs.addEvent(x+min(1-x,d_r_length)*uniform(),time,c1,lin);
							//cout << "not same dr in lin 1  at " << time << "\n";
							
							
							
							
						}
						else {
							lin=2;
							
							c='S';
							c1=c;
							if (l2.getContext(time)=='S') c='I';
							l2.addEvent(time,c);
							if (c=='S') c1='I';
							double_recs.addEvent(x+min(1-x,d_r_length)*uniform(),time,c1,lin);
							//cout << "not same dr in lin 1  at " << time << "\n";
						}
						
						
					}
					else {
						time=min(l1.getNextTime(time-wait_time),l2.getNextTime(time-wait_time));
					}
					
					
				}
			}
		}
		
		
	}
	
	
	i = 0;
	for(x=0.005;x<1;x+=0.005) 
	{
		t = getCoalTime(x,mrca_age,pos);
		fout << t << " ";
		if(t < 0) 
		{
			t=0;
		}
	}
	
	fout << '\n';
	
	pos.clear();
	mrca_age.clear();

	
	
	

}
  
  
}
