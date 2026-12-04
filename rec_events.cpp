#include <iostream> // For input/output
#include <fstream> // For file input/output
#include <string.h>  // For strcpy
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

void RecEvents::addEvent(double pos, double t, char c,int lin)
{
     rec_event event;
     event.time = t;
     event.position = pos;
     event.context = c; 
     event.lineage = lin;
     
     
     r.push_back(event);

}

rec_event RecEvents::getNextEvent(double act_pos)
{
 rec_event event;
 int i=0;
 event.position = 2;  
 double x=1;
 int j=-1;
 for (i=0; i < r.size();i++)
 {
     if (x > r[i].position && r[i].position < act_pos){
        j=i;
        event = r[i];
        x = r[i].position;
        }
     
 } 
 if (j>-1)  r.erase(r.begin()+j);
 return event;
}

void RecEvents::Update(double t,int lin)
{
 for (int i=0;i<r.size();i++)
 {
     if((r[i].lineage == lin) && (r[i].time>t))
     {
            r.erase(r.begin()+i);
            i--;           
     }
 }  
 
}
