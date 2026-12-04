#ifndef LINEAGES_
#define LINEAGES_

#include <vector>

using std::vector;




class Lineages;
struct Event;

class Lineages
{
 private:
         vector<Event> path; 
		 double age;
 public:
        Lineages();
        ~Lineages();
        char getContext(double t);                                              // returns context of lineage at time t
        void addEvent(double t,char type);
        void eraseEvents(double t);      
        void print();
        double getLastTime();
        char getLastContext();                                                  // returns last context in current history
        char getNextContext(double t);                                          // returns the next context after time t
        double getNextTime(double t);                                           // returns the time of the next context change
	void updateAge(double t);
	double getAge();
        void plot();
        void Clear();
        
};

struct Event
{
    
    double position;
    double time;
    int lineage;
    char context;
             
};



#endif 
