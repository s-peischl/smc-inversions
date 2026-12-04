#ifndef REC_EVETNS_
#define REC_EVENTS_

#include <vector>

using std::vector;




class RecEvents;
struct rec_event;


struct rec_event
{
    int lineage;
    double position;
    double time;    
    char context; 
};

class RecEvents
{
      private: 
               vector<rec_event> r;
      public:
             void addEvent(double t,double pos,char c, int lin);
             rec_event getNextEvent(double pos);
             void Update(double t,int lin);
             
};

#endif
