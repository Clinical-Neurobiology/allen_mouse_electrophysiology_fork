/**************************************************************
Copyright (C) 2010 Kevin Allen and Mariana Gil
paht_integration
Purpose: - analyse path integration data
Compile:g++ -Wall -g -o path_integration path_integration.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:18.10.2012
***************************************************************/

#define DEBUG
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  int num_arg_needed=3;
  double max_distance_from_nest_to_be_in=10;
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  bool with_p_opt=false;
  while ((opt=getopt(argc, argv, "d:p")) != -1)
    {
      switch (opt)
	{
	case  'd':
	  {
	    max_distance_from_nest_to_be_in=atof(optarg);
	    break;
	  }
	case  'p':
	  {
	    with_p_opt=true;
	    break;
	  }
	  
	default : 
	  {
	    return 1;
	  }
	}
    }
  non_opt_arguments=argc-optind; // number of non-option argument required
  if ((non_opt_arguments) !=  num_arg_needed)
    {
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name<< " position food zones"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << "KO474-D-t15.position KO474-D-t15.food KO474-D-t15.zones" << '\n';
      cerr << '\n';
      cerr <<".position file has 3 columns: time x y\n";
      cerr <<".food file has 1 column: had_mouse_food\n";
      cerr <<"option -d, set the maximum distance from the nest to be considered inside the nest\n";
      cerr <<"option -p, print the path for each state\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  
  // variables for file names
  string position_file_name;
  string food_file_name;
  string zones_file_name;
  position_file_name = argv[optind];
  food_file_name = argv[optind+1];
  zones_file_name = argv[optind+2];

  // pointers to array for the data of the files
  double* time;
  double* x;
  double* y;
  int* food;
  double center_x;
  double center_y;
  double nest_x;
  double nest_y;
  double *x_zones;
  double *y_zones;

  // calculated from the raw data
  double* speed;
  double* distance_from_nest;
  double* distance_from_center;
  double* heading;
  double* nest_angle_from_animal_position;
  double* heading_to_nest; 

  // to know how many lines there are in each file
  int position_lines = 0;
  int food_lines = 0;
  int zones_lines = 0;


  // additional variables to defined the states
  int* state;
  int* state_index_begin;
  int* state_index_end;
  int number_states;


  if(max_distance_from_nest_to_be_in<3)
    {
      cerr << prog_name << ": max_distance_from_nest_to_be_in should be larger or equal to 3 but it is " <<  max_distance_from_nest_to_be_in << '\n';
      return 1;
    }


  ////////////////////////////////////////////////////////////
  //////////////// read the position file /////////
  ///////////////////////////////////////////////////////////
  if(! file_length(prog_name, position_file_name, position_lines))
    {
      return 1;
    }
  time = new double[position_lines];
  x = new double[position_lines];
  y = new double[position_lines];

  if(! read_three_columns_file(prog_name, position_file_name, time,x,y, position_lines))
    {
      delete[] time;
      delete[] x;
      delete[] y;
      return 1;
    }

  ////////////////////////////////////////////////////////////
  //////////////// read the food file /////////
  ///////////////////////////////////////////////////////////
  if(! file_length(prog_name, food_file_name, food_lines))
    {
      return 1;
    }
  food = new int[food_lines];
  if(! read_one_column_file(prog_name, food_file_name, food, food_lines))
    {
      delete[] time;
      delete[] x;
      delete[] y;
      delete[] food;
      return 1;
    }

  //  cerr << "Number of lines in " << food_file_name << ": " << food_lines << '\n';

  if(food_lines!=position_lines)
    {
      cerr << prog_name << ": the lenght of " << food_file_name << " is not equal to the length of " << position_file_name << '\n';
      cerr << "position_lines: " << position_lines << " food_lines: " << food_lines << '\n';
      delete[] time;
      delete[] x;
      delete[] y;
      delete[] food;
      return 1;
    }


  /////////////////////////////////////////////////////////
  //////////////// read the zones file /////////
  ////////////////////////////////////////////////////////
  // first line is x_center y_center
  // second line is x_nest y_nest
 if(! file_length(prog_name, zones_file_name, zones_lines))
    {
      return 1;
    }
  if(zones_lines!=2)
   {
     cerr << prog_name << ": " << zones_file_name << " should have 2 lines but has " << zones_lines << " lines\n";
     delete[] time;
     delete[] x;
     delete[] y;
     delete[] food;
     return 1; 
   }
  x_zones = new double[zones_lines];
  y_zones= new double [zones_lines];
  if(! read_two_columns_file(prog_name, zones_file_name, x_zones,y_zones, zones_lines))
    {
      delete[] time;
      delete[] x;
      delete[] y;
      delete[] food;
      delete[] x_zones;
      delete[] y_zones;
      return 1;
    }
 center_x=x_zones[0];
 center_y=y_zones[0];
 nest_x=x_zones[1];
 nest_y=y_zones[1];



  // calculate the speed
 speed=new double[position_lines];
 speed_from_position(x,y, speed, position_lines,1,1, 1.0, 12.5);

 // calculate the distance from nest
 distance_from_nest=new double[position_lines] ;
 for (int i = 0 ; i < position_lines; i++)
   {
     if(x[i]!=-1)
       {
	 distance_from_nest[i]=distance(x[i], y[i], nest_x, nest_y);
       }
     else
       {
	 distance_from_nest[i]=-1.0;
       }
   }

 // calculate the distance from center
 distance_from_center=new double[position_lines] ;
 for (int i = 0 ; i < position_lines; i++)
   {
     if(x[i]!=-1)
       {
	 distance_from_center[i]=distance(x[i], y[i], center_x, center_y);
       }
     else
       {
	 distance_from_center[i]=-1.0;
       }
   }

 // calculate the angle of the nest relative to the animal position
 // east=0, north = 90, west=180, south=270
 nest_angle_from_animal_position=new double[position_lines];
 for(int i = 0; i < position_lines;i++)
   {
     if(x[i]!=-1&&x[i-1]!=-1)
       {
	 nest_angle_from_animal_position[i]=hux_heading(nest_x-x[i] ,nest_y-y[i]);
       }
     else
       {
	 nest_angle_from_animal_position[i]=-1.0;
       }
   }

 // calculate the heading of the animal
 // east=0, north = 90, west=180, south=270
 heading=new double[position_lines];
 heading[0]=-1;
 for(int i = 1; i < position_lines;i++)
   {
     if(x[i]!=-1&&x[i-1]!=-1)
       {
	 heading[i]=hux_heading(x[i]-x[i-1] , y[i]-y[i-1] );
       }
     else
       {
	 heading[i]=-1.0;
       }
   }
 
 // calculate the angle between the heading and nest_angle_from_center
 heading_to_nest=new double[position_lines];
 heading_to_nest[0]=-1;
 for(int i = 1; i < position_lines;i++)
   {
     if(heading[i]!=-1&&nest_angle_from_animal_position[i]!=-1)
       {
	 heading_to_nest[i]=nest_angle_from_animal_position[i]-heading[i];
	 if(heading_to_nest[i]>180)
	   {
	     heading_to_nest[i]=heading_to_nest[i]-360;
	   }
	 if(heading_to_nest[i]<-180)
	   {
	     heading_to_nest[i]=heading_to_nest[i]+360;
	   }
       }
     else
       {
	 heading_to_nest[i]=-1.0;
       }
   }


 ////////////////////////////////////////////////////////////////////////////////////
 /// now we find the state that the animal was in  ///
 ////////////////////////////////////////////////////////////////////////////////////
 /*
   state=0: in the nest
   state=1: outward journey
   state=2: inward_with_food
   state=3: inward_no_food, the animal has lost the food and need to go back to nest
  */
 state= new int[position_lines];
 state_index_begin= new int[position_lines];
 state_index_end= new int[position_lines];
 number_states=0;

 // force the program to start in the nest state, just in case the video started a bit late
 state[0]=0;
 state_index_begin[0]=0;

 for(int i = 0; i < position_lines;i++)
   {
     if (x[i]!=-1&&y[i]!=-1)
       {
	 // state 0, in the nest
	 if(distance_from_nest[i]<=max_distance_from_nest_to_be_in && 
	    state[number_states]!=0)
	   {
	     // end the previous state
	     state_index_end[number_states]=i;
	     // add a new state
	     number_states++;
	     state[number_states]=0;
	     state_index_begin[number_states]=i;
	   }
	 
	 // state 1, outward journey from the nest
	 if(distance_from_nest[i]>max_distance_from_nest_to_be_in &&
	    food[i]==0 &&
	    state[number_states]==0)
	   {
	     // end the previous state
	     state_index_end[number_states]=i;
	     // add a new state
	     number_states++;
	     state[number_states]=1;
	     state_index_begin[number_states]=i;
	   }
	 
	 // state 2, inward journey with the food
	 if(distance_from_nest[i]>max_distance_from_nest_to_be_in &&
	    food[i]==1 &&
	    state[number_states]!=2)
	   {
	     // end the previous state
	     state_index_end[number_states]=i;
	     // add a new state
	     number_states++;
	     state[number_states]=2;
	     state_index_begin[number_states]=i;
	   }
	 
	 // state 3, lost the food and should be going back to the nest
	 if(distance_from_nest[i]>max_distance_from_nest_to_be_in &&
	    food[i]==0 &&
	    state[number_states]==2)
	   {
	     // end the previous state
	     state_index_end[number_states]=i;
	     // add a new state
	     number_states++;
	     state[number_states]=3;
	     state_index_begin[number_states]=i;
	   }
       }
   }
 // give the last possible time to the state_index_end
 state_index_end[number_states]=position_lines;

 

 if(with_p_opt)
   { 
     // print the path for each segment for which the animal was in a given state
     for (int i = 0; i < number_states ;i++)
       {
	 for (int j = state_index_begin[i]; j < state_index_end[i]; j++)
	   {
	     cout << i << " " << state[i] << " " << x[j] << " " << y[j] << '\n';
	   }
       }
   }


  delete[] time;
  delete[] x;
  delete[] y;
  delete[] food;
  delete[] x_zones;
  delete[] y_zones;
  delete[] speed;
  delete[] distance_from_nest;
  delete[] distance_from_center;
  delete[] heading;
  delete[] heading_to_nest;
  delete[] state;
  delete[] state_index_begin;
  delete[] state_index_end;
}
