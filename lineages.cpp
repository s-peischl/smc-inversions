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

using namespace std;
using namespace boost::math;

Lineages::Lineages()
{
}
                    
                    
Lineages::~Lineages()
{
}

char Lineages::getContext(double t)
{
  int i=0;   
  for(i=0;i<path.size();i++) if(t<path[i].time) return(path[i-1].context);
  return((path.back()).context);
}


void Lineages::addEvent(double t,char type)
{
  Event e;
  e.time = t;
  e.context = type;
  path.push_back(e);
}
       

void Lineages::eraseEvents(double t)
{ 
   int d;
   vector<Event>::iterator it;
   if(path.size()>1){
   for(it = path.begin();it != path.end();it++) 
   { 

          if(t < it->time) 
          { 
               path.erase(it,path.end()); 
               return;
          } 
   } 
   } 
}
   
void Lineages::print()
{
  vector<Event>::iterator it;
  cout << endl << " __________________________________________ " << endl;
  for(it = path.begin();it != path.end();it++) {cout << endl << "time: " << it->time << "     context: " << it->context;}
  cout << endl << " __________________________________________";
     
}

void Lineages::plot()
{
 double t=0;
 double t_end = 1;
 cout << endl;
 for(t=0;t+=0.1;t<=t_end)
 cout<<getContext(t);
     
}

double Lineages::getLastTime()
{
  return (path.back()).time;
}

char Lineages::getLastContext()
{
  
  if(path.size()>1)  return (path.back()).context;
  else return (path.front()).context;
}

char Lineages::getNextContext(double t)
{ 
   
   vector<Event>::iterator it;
   it = path.begin();
   if(path.size()>1){
   for(it = path.begin();it != path.end();it++) 
   { 

          if(t < it->time) 
          { 
               return(it->context);
          } 
   } 
   } 
   return it->context;
}

double Lineages::getNextTime(double t)
{ 
   
   vector<Event>::iterator it;
   it = path.begin();
   
   for(it = path.begin();it != path.end();it++) 
   { 
          if(t < it->time) 
          { 
               return(it->time);
          } 
   } 
   
   return numeric_limits<double>::infinity( );
}


  
void Lineages::Clear()
{
path.clear();
}

