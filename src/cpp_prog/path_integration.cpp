/**************************************************************
Copyright (C) 2012 Kevin Allen and Mariana Gil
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
  double periphery_distance_from_center=37.5;
  double max_speed_in_nest=5;
  int num_velocity_bins=5;
  double cm_to_look_ahead_for_angular_deviation_after_periphery=15;
  double sampling_rate_position=12.5;
  string previous_nest_file_name;
  int non_opt_arguments; // given by the user
  int opt; // to get the option
  bool with_p_opt=false;
  bool with_s_opt=false;
  bool with_a_opt=false;
  bool with_e_opt=false;
  bool with_h_opt=false;
  bool with_o_opt=false;
  bool with_v_opt=false;
  bool with_f_opt=false;
  bool with_n_opt=false;
  while ((opt=getopt(argc, argv, "m:c:d:psaehov:f:n:l:")) != -1)
    {
      switch (opt)
	{
	case  'd':
	  {
	    max_distance_from_nest_to_be_in=atof(optarg);
	    break;
	  }
	case  'c':
	  {
	    periphery_distance_from_center=atof(optarg);
	    break;
	  }
	case  'm':
	  {
	    max_speed_in_nest=atof(optarg);
	    break;
	  }
	case  'e':
	  {
	    with_e_opt=true;
	    break;
	  }
	case  'p':
	  {
	    with_p_opt=true;
	    break;
	  }
	case  's':
	  {
	    with_s_opt=true;
	    break;
	  }
	case  'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case  'h':
	  {
	    with_h_opt=true;
	    break;
	  }
	case  'o':
	  {
	    with_o_opt=true;
	    break;
	  }
	case  'v':
	  {
	    num_velocity_bins=atoi(optarg);
	    with_v_opt=true;
	    break;
	  }
	case  'f':
	  {
	    num_velocity_bins=atoi(optarg);
	    with_f_opt=true;
	    break;
	  }
	case  'n':
	  {
	    previous_nest_file_name=optarg;
	    with_n_opt=true;
	    break;
	  }
	case  'l':
	  {
	    cm_to_look_ahead_for_angular_deviation_after_periphery=atof(optarg);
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
      cerr <<"Here is an example: "<< prog_name << " 474-d-t15.position 474-d-t15.food 474-d-t15.zones" << '\n';
      cerr << '\n';
      cerr <<".position file has 3 columns: time x y\n";
      cerr <<".food file has 1 column: had_mouse_food\n";
      cerr<<".zones file has the center of the arena and the nest coordinates\n";
      cerr <<"option -d, set the maximum distance from the nest to be considered inside the nest\n";
      cerr <<"option -c, set the distance from the center to be considered at the periphery of the arena\n";
      cerr <<"option -p, print the path for each state\n";
      cerr <<"option -s, print data relative to each state the animal was in\n";
      cerr <<"option -h, print data relative to successful homings (end in nest with food)\n";
      cerr <<"option -o, print data relative to outward journey between the nest and the food\n";
      cerr <<"option -a, print all the raw data that were calculated from the path\n";
      cerr <<"option -m, set max speed to be in the nest\n";
      cerr <<"option -e, print the number of errors (state 2 not followed by state 0)\n";
      cerr <<"option -v, print the velocity of the path for state 2 that reached periphery and with less than 45 degree deviation, from taking up the food to the end of the state\n";
      cerr <<"option -f, print the velocity of the path for state 1 that reached food, from leaving the nest to reaching the food\n";
      cerr <<"option -n, give a name of a file with the position of a nest in it. The coordinate will be used to calculate the angles relative to the nest. Option used to check performance against the previous position of the nest\n"; 
      cerr <<"option -l, set cm_to_look_ahead_for_angular_deviation_after_periphery\n";
      cerr << "output with -s , -o or -h is\n";
      cerr << "1 no\n2 state\n3 time_start\n4 time_end\n5 duration_sec\n6 mean_speed\n7 distance_travelled\n8 distance_begining_end_points\n9 distance_begining_end_points/distance_travelled\n10 max_speed\n11 heading_to_nest_at_max_speed\n12 final_angular_deviation\n13 angle_nest_to_center\n14 final_angular_deviation_from_nest\n15 distance_travelled_to_first_periphery\n16 time_at_first_periphery\n17 max_speed_before_periphery\n18 time_max_speed_before_periphery\n19 heading_to_nest_at_max_speed_before_periphery\n20 angular_deviation_at_first_periphery\n21 max_distance_from_center\n22 final_distance_from_the_nest\n23 x_at_first_periphery\n24 y_at_first_periphery\n25 angle_of_animal_to_center_at_periphery\n26 angular_deviation_15_cm_after_first_periphery\n27 sum_heading_delta\n28 sum_heading_delta_distance\n";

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
  double* distance_session;
  double* distance_from_nest;
  double* distance_from_center;
  double* heading;
  double* heading_diff; // difference of heading from previous heading
  double* nest_angle_from_animal_position;
  double* heading_to_nest;
  double* position_angle_of_animal_to_center;
  double angle_nest_to_center;
  double* ptr;
  double* ptrp;
  int size;

  // to know how many lines there are in each file
  int position_lines = 0;
  int food_lines = 0;
  int zones_lines = 0;


  // additional variables to defined the states
  int* state;
  int* state_index_begin;
  int* state_index_end;
  int number_states;

  // variable to characterise behaviour in each state
  double* time_sec;
  double* distance_travelled;
  double* distance_begining_end;
  double* mean_speed;
  double* max_speed;
  int* max_speed_index;
  double* heading_to_nest_at_max_speed;
  double* final_angular_deviation;
  double* final_angular_deviation_from_nest;
  double* final_distance_from_the_nest;
  int* index_first_periphery;
  double* angular_deviation_at_first_periphery;
  double* distance_travelled_to_first_periphery;
  double* time_max_speed_before_periphery;
  int* max_speed_index_before_periphery;
  double* max_speed_before_periphery;
  double* heading_to_nest_at_max_speed_before_periphery;
  double* x_at_first_periphery;
  double* y_at_first_periphery;
  double* angle_of_animal_to_center_at_periphery;
  double* time_at_first_periphery;
  double* max_distance_from_center;
  double* angular_deviation_just_after_first_periphery;
  double* sum_heading_delta;
  double* sum_heading_delta_distance;

  // if using -n option, will read previous nest coordinate from a file
  // only affect the calculated angles, states will be calculated using the
  // coordinates given in the zones file.

  int previous_nest_lines;
  double x_nest_for_angle;
  double y_nest_for_angle;

  if(max_distance_from_nest_to_be_in<3)
    {
      cerr << prog_name << ": max_distance_from_nest_to_be_in should be larger or equal to 3 but it is " <<  max_distance_from_nest_to_be_in << '\n';
      return 1;
    }
  if(with_p_opt==true && with_s_opt==true)
    {
      cerr << prog_name << ": It does not make much sense to use options -s and -p together\n";
      return 1;
    }
  if(with_s_opt==true&&with_e_opt==true)
    {
      cerr << prog_name << ": should not use -e and -s at the same time\n";
      return 1;
    }
  if(with_p_opt==true&&with_e_opt==true)
    {
      cerr << prog_name << ": should not use -p and -e at the same time\n";
      return 1;
    }
  if(with_s_opt==true&&with_h_opt==true)
    {
      cerr << prog_name << ": should not use -s and -h at the same time\n";
      return 1;
    }
  if(with_e_opt==true&&with_h_opt==true)
    {
      cerr << prog_name << ": should not use -e and -h at the same time\n";
      return 1;
    }
  if(with_p_opt==true&&with_h_opt==true)
    {
      cerr << prog_name << ": should not use -p and -h at the same time\n";
      return 1;
    }
  if(with_o_opt==true&&with_h_opt==true)
    {
      cerr << prog_name << ": should not use -o and -h at the same time\n";
      return 1;
    }

  if(with_s_opt==true&&with_o_opt==true)
    {
      cerr << prog_name << ": should not use -s and -o at the same time\n";
      return 1;
    }
  if(with_e_opt==true&&with_o_opt==true)
    {
      cerr << prog_name << ": should not use -e and -o at the same time\n";
      return 1;
    }
  if(with_p_opt==true&&with_o_opt==true)
    {
      cerr << prog_name << ": should not use -p and -o at the same time\n";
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


 /////////////////////////////////////////////////////
 //// read the previous nest file ////
 //// if option -n given               /////
 ///////////////////////////////////////////////////
 if(with_n_opt)
   { // use the nest from the previous nest file to calculate the angles
     if(! file_length(prog_name, previous_nest_file_name, previous_nest_lines))
       {
	 return 1;
       }
     if(previous_nest_lines!=1)
       {
	 cerr << prog_name << ": " << previous_nest_file_name << " should have 1 line but has " << previous_nest_lines << " lines\n";
	 delete[] time;
	 delete[] x;
	 delete[] y;
	 delete[] food;
	 delete[] x_zones;
	 delete[] y_zones;
	 return 1; 
       }
     if(! read_two_columns_file(prog_name, previous_nest_file_name, &x_nest_for_angle,&y_nest_for_angle, previous_nest_lines))
       {
	 delete[] time;
	 delete[] x;
	 delete[] y;
	 delete[] food;
	 delete[] x_zones;
	 delete[] y_zones;
	 return 1;
       }
   }
 else
   {
     // by default use the nest from the zones file to calculate the angles
     x_nest_for_angle=nest_x;
     y_nest_for_angle=nest_y;
   }
 
 /// do check of the data given by user to make sure it makes sense.
 for (int i = 0; i < food_lines;i++)
   {
     if(food[i]!=0&&food[i]!=1)
       {
	 cerr << prog_name << ": " << "values in food array should be 0 or 1 but is " << food[i] <<  " at index " << i << "\n";
	 delete[] time;
	 delete[] x;
	 delete[] y;
	 delete[] food;
	 delete[] x_zones;
	 delete[] y_zones;
	 return 1;
       }
   }

  // calculate the speed
 speed=new double[position_lines];
 speed_from_position(x,y, speed, position_lines,1,1, 1.0, sampling_rate_position);


 // calculate the distance travelled
 distance_session=new double[position_lines];
 int first_valid_index=-1;
 double last_x,last_y;
 // find the first valid in the array
 for (int i = 0 ; i < position_lines; i++)
   {
     if(x[i]==-1&&first_valid_index==-1)
       {
	 distance_session[i]=-1;
       }
     if(x[i]==-1&&first_valid_index!=-1)
       {
	 distance_session[i]=distance_session[i-1];
       }
     if(x[i]!=-1&&first_valid_index!=-1)
       {
	 distance_session[i]=distance_session[i-1]+distance(last_x,last_y, x[i], y[i]);
	 last_x=x[i];
	 last_y=y[i];
       }
     if(x[i]!=-1&&first_valid_index==-1)
       {
	 first_valid_index=i;
	 last_x=x[i];
	 last_y=y[i];
	 distance_session[i]=0;
       }
   }
 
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
	 nest_angle_from_animal_position[i]=hux_heading(x_nest_for_angle-x[i] ,y_nest_for_angle-y[i]);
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
 
 
 heading_diff=new double[position_lines]; // difference of heading from previous heading
 heading_diff[0]=-1;
 for(int i = 1; i < position_lines;i++)
   {
     if(heading[i]!=-1&&heading[i-1]!=-1)
       {
	 heading_diff[i]=heading_delta(heading[i],heading[i-1]);
       }
     else
       {
	 heading_diff[i]=-1.0;
       }
   }
 

 // calculate the angle between the heading and nest_angle_from_animal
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

 // calculate the angle of the position of the animal relative to center of arena
 position_angle_of_animal_to_center=new double[position_lines];
 for(int i = 0; i < position_lines;i++)
   {
     if(x[i]!=-1)
       {
	 position_angle_of_animal_to_center[i]=hux_heading(x[i]-center_x , y[i]-center_y);
       }
     else
       {
	 position_angle_of_animal_to_center[i]=-1.0;
       }
   }
 angle_nest_to_center=hux_heading(x_nest_for_angle-center_x,y_nest_for_angle-center_y);
 
 ////////////////////////////////////////////////////////////////////////////////////
 /// now we find the states that the animal was in  ///
 ////////////////////////////////////////////////////////////////////////////////////
 /*
   state=0: in the nest
   state=1: outward journey
   state=2: inward_with_food
   state=3: inward_no_food, the animal has lost the food and need to go back to nest
   
   the states are obtained using distance from nest, food array and speed array
   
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
	    speed[i]<max_speed_in_nest &&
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
 state_index_end[number_states]=position_lines-1;
 number_states++;


 // there are some false detections of arrival to the nest with the food.
 // they result in a series of 202 states, because the animal then goes out
 // from the nest with the food, loop here to remove these events
 for (int i = 1; i < number_states-1; i++)
   {
     if(state[i-1]==2&&state[i]==0&&state[i+1]==2)
       {// found a 202 state
 	 // end of first 2 is set to end of last 2.
 	 state_index_end[i-1]=state_index_end[i+1];
 	 //delete the 0 and second 2 states
 	 // by moving later states by 2
 	 for(int j = i; j < number_states-2;j++)
 	   {
 	     state_index_begin[j]=state_index_begin[j+2];
 	     state_index_end[j]=state_index_end[j+2];
 	     state[j]=state[j+2];
 	   }
 	 number_states=number_states-2;
 	 i=i-1; // to check the new sequence that we just created
       }
   }

 
 if(with_p_opt)
   { 
     // print the path for each segment for which the animal was in a given state
     for (int i = 0; i < number_states ;i++)
       {
	 for (int j = state_index_begin[i]; j < state_index_end[i]; j++)
	   {
	     cout << i << " " << state[i] <<  time[j] << " " << x[j] << " " << y[j] << '\n';
	   }
       }
   }
 if(with_a_opt)
   {
     for(int i = 0; i < position_lines; i++)
       {
	 cout << i << " " 
	      << time[i] << " "
	      << x[i] << " " 
	      << y[i] << " " 
	      << speed[i] << " " 
	      << distance_session[i] << "\n";
	   //	      << distance_from_nest[i] << " "
	   //  << nest_angle_from_animal_position[i] << " "
	   //  << heading[i] << " "
	   //  << heading_to_nest[i] << "\n";
       }
   }

 if(with_s_opt||with_h_opt||with_o_opt||with_v_opt||with_f_opt)
   {
     // get information regarding each state
     time_sec= new double[number_states];
     mean_speed= new double[number_states];
     distance_travelled= new double[number_states];
     max_speed= new double[number_states];
     max_speed_index = new int[number_states];
     heading_to_nest_at_max_speed= new double[number_states];
     final_angular_deviation= new double[number_states];
     final_angular_deviation_from_nest= new double[number_states];
     final_distance_from_the_nest= new double[number_states];
     index_first_periphery= new int[number_states];
     angular_deviation_at_first_periphery= new double[number_states];
     distance_travelled_to_first_periphery= new double[number_states];
     time_at_first_periphery = new double[number_states];
     time_max_speed_before_periphery = new double[number_states];
     max_speed_index_before_periphery = new int[number_states];
     max_speed_before_periphery = new double[number_states];
     x_at_first_periphery = new double[number_states];
     y_at_first_periphery = new double[number_states];
     heading_to_nest_at_max_speed_before_periphery = new double[number_states];
     distance_begining_end= new double[number_states];
     max_distance_from_center = new double[number_states];
     angle_of_animal_to_center_at_periphery = new double [number_states];
     angular_deviation_just_after_first_periphery = new double [number_states];
     sum_heading_delta = new double[number_states];
     sum_heading_delta_distance = new double[number_states];
     
     // calculate the time in each state
     for (int i =0; i < number_states; i++)
       {
     	 if(i==0)
     	   { // the time in tracking starts when the mouse is first detected, here we force to start at time 0 to calculate the time
     	     time_sec[i]=time[state_index_end[i]];
     	   }
     	 else
     	   {
     	     time_sec[i]=time[state_index_end[i]]-time[state_index_begin[i]];
     	   }
       }
     //  calculate the speed-related scores
     for (int i =0; i < number_states; i++)
       {
     	 ptr=speed+state_index_begin[i]; // set a pointer to the right place in array of speed
     	 size=state_index_end[i]-state_index_begin[i]; // get the size of the array to analyze
	 if(size!=0)
	   {
	     mean_speed[i]=mean(size, ptr, -1.0);
	     max_speed[i]=find_max(size,ptr,max_speed_index[i]);
	     if (mean_speed[i]!=-1)
	       {
		 distance_travelled[i]=mean_speed[i]*time_sec[i];
	       }
	     else
	       {
		 distance_travelled[i]=-1;
	       }
	   }
	 else
	   {
	     mean_speed[i]=-1;
	     max_speed[i]=-1;
	     distance_travelled[i]=-1;
	     max_speed_index[0]=0;
	   }
       }
   
     //   calculate the sum_heading_delta
     for (int i =0; i < number_states; i++)
       {
     	 ptr=heading_diff+state_index_begin[i]; // set a pointer to the right place in array of speed
     	 size=state_index_end[i]-state_index_begin[i]; // get the size of the array to analyze
	 if(size!=0)
	   {
	     sum_heading_delta[i]=sum(size, ptr, -1.0);
	   }
	 else
	   {
	     sum_heading_delta[i]=-1;
	   }
       }
     
     // calculate the sum_heading_delta_distance
     for (int i =0; i < number_states; i++)
       {
	 //ptr=heading_diff+state_index_begin[i]; // set a pointer to the right place in array of speed
     	 size=state_index_end[i]-state_index_begin[i]; // get the size of the array to analyze
	 if(size!=0)
	   {
	     sum_heading_delta_distance[i]=0;
	     for(int j = 0; j < size; j++)
	       {
		 if(heading_diff[state_index_begin[i]+j]!=-1&&speed[state_index_begin[i]+j]!=-1&&speed[state_index_begin[i]+j]!=0)
		   {
		     sum_heading_delta_distance[i]=sum_heading_delta_distance[i]+(heading_diff[state_index_begin[i]+j]/ (speed[state_index_begin[i]+j]/sampling_rate_position));
		   }
	       }
	   }
	 else
	   {
	     sum_heading_delta_distance[i]=-1;
	   }
       }
     

     // calculate the distance between the start and end point of the state
     for (int i =0; i < number_states; i++)
       {
	 distance_begining_end[i]=distance(x[state_index_begin[i]], y[state_index_begin[i]], x[state_index_end[i]], y[state_index_end[i]]);
       }
      
     // // calculate the final angular deviation from the nest (all relative to center of table)
     for (int i =0; i < number_states; i++)
       {
	 heading_to_nest_at_max_speed[i]=-1;
	 size=state_index_end[i]-state_index_begin[i]; // get the size of the array to analyze
	 if(size>0)
	   {
	     ptr=heading_to_nest+state_index_begin[i]; // set a pointer to the right place in array
	     //cerr << "state: " << i << " state_index_begin[i]:" << state_index_begin[i]  << " max_speed_index[i]:" << max_speed_index[i] << '\n';
	     heading_to_nest_at_max_speed[i]=ptr[max_speed_index[i]];
	   }
       }
     
     // calculate the angle between the position of the mouse at end and the position of the nest (relative to center)
     for (int i =0; i < number_states; i++)
       {
     	 final_angular_deviation[i]=position_angle_of_animal_to_center[state_index_end[i]];
	 final_angular_deviation_from_nest[i]=angle_nest_to_center-final_angular_deviation[i];
     	 if(final_angular_deviation_from_nest[i]>180)
     	   {
     	     final_angular_deviation_from_nest[i]=final_angular_deviation_from_nest[i]-360;
     	   }
     	 if(final_angular_deviation_from_nest[i]<-180)
     	   {
     	     final_angular_deviation_from_nest[i]=final_angular_deviation_from_nest[i]+360;
     	   }
       }
     
     // calculate the final distance from the nest
     for (int i =0; i < number_states; i++)
       {
     	 final_distance_from_the_nest[i]=distance(x[state_index_end[i]], y[state_index_end[i]], nest_x, nest_y);
       }
     
     // calculate scores (angular deviation) at the time the animal first reaches the periphery
     for (int i =0; i < number_states; i++)
       {
	 index_first_periphery[i]=-1;
     	 angular_deviation_at_first_periphery[i] = -1;
	 distance_travelled_to_first_periphery[i] = -1;
	 angle_of_animal_to_center_at_periphery[i]=-1;
	 heading_to_nest_at_max_speed_before_periphery[i]=-1;
	 x_at_first_periphery[i]=-1;
	 y_at_first_periphery[i]=-1;
	 time_at_first_periphery[i] = -1;
	 angular_deviation_just_after_first_periphery[i] = -1;
     	 // check if the animal get to periphery
     	 ptr=distance_from_center+state_index_begin[i]; // set a pointer to the right place in array of distance
	 ptrp=speed+state_index_begin[i]; // set a pointer to the right place in the speed array
     	 size=state_index_end[i]-state_index_begin[i]; // get the size of the array to analyze
	 if(size>0)
	   {
	     max_distance_from_center[i]=find_max(size,ptr);
	     for (int j = 0; j < size; j++)
	       {
		 if(ptr[j]>periphery_distance_from_center)
		   { // we reached the periphery
		     
		     index_first_periphery[i]=state_index_begin[i]+j;
		     // get the x and y
		     x_at_first_periphery[i]=x[state_index_begin[i]+j];
		     y_at_first_periphery[i]=y[state_index_begin[i]+j];
		     
		     angle_of_animal_to_center_at_periphery[i]=position_angle_of_animal_to_center[state_index_begin[i]+j];
		     angular_deviation_at_first_periphery[i]=angle_nest_to_center-position_angle_of_animal_to_center[state_index_begin[i]+j];
		     if(angular_deviation_at_first_periphery[i]>180)
		       {
			 angular_deviation_at_first_periphery[i]=angular_deviation_at_first_periphery[i]-360;
		       }
		     if(angular_deviation_at_first_periphery[i]<-180)
		       {
			 angular_deviation_at_first_periphery[i]=angular_deviation_at_first_periphery[i]+360;
		       }

		     distance_travelled_to_first_periphery[i]=distance_session[state_index_begin[i]+j]-distance_session[state_index_begin[i]];
		     time_at_first_periphery[i]=time[state_index_begin[i]+j];
		     if(j!=0)
		       {
		     	 max_speed_before_periphery[i]=find_max(j,ptrp,max_speed_index_before_periphery[i]);
		     	 time_max_speed_before_periphery[i]=time[state_index_begin[i]+max_speed_index_before_periphery[i]];
		       }
		     else
		       {
			 max_speed_before_periphery[i]=ptrp[j];
			 max_speed_index_before_periphery[i]=0;
		     	 time_max_speed_before_periphery[i]=time[state_index_begin[i]];
		       }
		     heading_to_nest_at_max_speed_before_periphery[i]=heading_to_nest[state_index_begin[i]+max_speed_index_before_periphery[i]];
		     
		     // look a given number of cm ahead on the path to get the angular_deviation_just_after_first_periphery[i]
		     int k=j;
		     while(k<size&
			   distance_session[state_index_begin[i]+k]-distance_session[state_index_begin[i]+j]<cm_to_look_ahead_for_angular_deviation_after_periphery)
		       {
			 k++;
		       }
		     if(distance_session[state_index_begin[i]+k]-distance_session[state_index_begin[i]+j]>=cm_to_look_ahead_for_angular_deviation_after_periphery)
		       { // if we are here, the animal ran the minimum distance after periphery, get the angular deviation at k
			 angular_deviation_just_after_first_periphery[i]=angle_nest_to_center-position_angle_of_animal_to_center[state_index_begin[i]+k];
			 if(angular_deviation_just_after_first_periphery[i]>180)
			   {
			     angular_deviation_just_after_first_periphery[i]=angular_deviation_just_after_first_periphery[i]-360;
			   }
			 if(angular_deviation_just_after_first_periphery[i]<-180)
			   {
			     angular_deviation_just_after_first_periphery[i]=angular_deviation_just_after_first_periphery[i]+360;
			   }
		       }
		     j=size;
		   }
	       }
	   }
	 else
	   {
	     angular_deviation_at_first_periphery[i]=-1;
	     max_distance_from_center[i]=-1;
	     angular_deviation_just_after_first_periphery[i]=-1;
	   }
       } 
     
     if(with_s_opt)
       {
	 for (int i = 0; i < number_states; i++)
	   {
	     cout << i << " "
		  << state[i] << " "
		  << time[state_index_begin[i]] << " "
		  << time[state_index_end[i]] << " " 
		  << time_sec[i] << " " 
		  << mean_speed[i] << " " 
		  << distance_travelled[i] << " " 
		  << distance_begining_end[i] << " " 
		  << distance_begining_end[i]/distance_travelled[i] << " " 
		  << max_speed[i] << " " 
		  << heading_to_nest_at_max_speed[i] <<  " " 
		  << final_angular_deviation[i] << " "
		  << angle_nest_to_center << " "
		  << final_angular_deviation_from_nest[i] << " "
		  << distance_travelled_to_first_periphery[i] << " " 
		  << time_at_first_periphery[i] << " "
		  << max_speed_before_periphery[i] << " " 
		  << time_max_speed_before_periphery[i] << " " 
		  << heading_to_nest_at_max_speed_before_periphery[i] << " " 
		  << angular_deviation_at_first_periphery[i] << " "
		  << max_distance_from_center[i] << " " 
		  << final_distance_from_the_nest[i] << " "
		  << x_at_first_periphery[i] << " " 
		  << y_at_first_periphery[i] << " "
		  << angle_of_animal_to_center_at_periphery[i] << " "
		  << angular_deviation_just_after_first_periphery[i]  << " "
		  << sum_heading_delta[i] << " " 
		  << sum_heading_delta_distance[i] << "\n";
	   }
       }
     if(with_h_opt)
       { // print state 2 of 0-1-2-0 series
	 for (int i = 2; i < number_states-1; i++)
	   {
	     if(state[i-2]==0&&state[i-1]==1&&state[i]==2&&state[i+1]==0)
	       {
		 cout << i << " "
		      << state[i] << " "
		      << time[state_index_begin[i]] << " "
		      << time[state_index_end[i]] << " " 
		      << time_sec[i] << " " 
		      << mean_speed[i] << " " 
		      << distance_travelled[i] << " " 
		      << distance_begining_end[i] << " " 
		      << distance_begining_end[i]/distance_travelled[i] << " " 
		      << max_speed[i] << " " 
		      << heading_to_nest_at_max_speed[i] <<  " " 
		      << final_angular_deviation[i] << " "
		      << angle_nest_to_center << " "
		      << final_angular_deviation_from_nest[i] << " "
		      << distance_travelled_to_first_periphery[i] << " " 
		      << time_at_first_periphery[i] << " "
		      << max_speed_before_periphery[i] << " " 
		      << time_max_speed_before_periphery[i] << " " 
		      << heading_to_nest_at_max_speed_before_periphery[i] << " " 
		      << angular_deviation_at_first_periphery[i] << " "
		      << max_distance_from_center[i] << " " 
		      << final_distance_from_the_nest[i] << " "
		      << x_at_first_periphery[i] << " " 
		      << y_at_first_periphery[i] << " "
		      << angle_of_animal_to_center_at_periphery[i] << " "
		      << angular_deviation_just_after_first_periphery[i]  << " " 
		      << sum_heading_delta[i] << " "
		      << sum_heading_delta_distance[i] << "\n";
	       }	
	   }
       }
     if(with_o_opt)
       { // print state 1 of 0-1-2 series
	 for (int i = 1; i < number_states-1; i++)
	   {
	     if(state[i-1]==0&&state[i]==1&&state[i+1]==2)
	       {
		 cout << i << " "
		      << state[i] << " "
		      << time[state_index_begin[i]] << " "
		      << time[state_index_end[i]] << " " 
		      << time_sec[i] << " " 
		      << mean_speed[i] << " " 
		      << distance_travelled[i] << " " 
		      << distance_begining_end[i] << " " 
		      << distance_begining_end[i]/distance_travelled[i] << " " 
		      << max_speed[i] << " " 
		      << heading_to_nest_at_max_speed[i] <<  " " 
		      << final_angular_deviation[i] << " "
		      << angle_nest_to_center << " "
		      << final_angular_deviation_from_nest[i] << " "
		      << distance_travelled_to_first_periphery[i] << " " 
		      << time_at_first_periphery[i] << " "
		      << max_speed_before_periphery[i] << " " 
		      << time_max_speed_before_periphery[i] << " " 
		      << heading_to_nest_at_max_speed_before_periphery[i] << " " 
		      << angular_deviation_at_first_periphery[i] << " "
		      << max_distance_from_center[i] << " " 
		      << final_distance_from_the_nest[i] << " "
		      << x_at_first_periphery[i] << " " 
		      << y_at_first_periphery[i] << " "
		      << angle_of_animal_to_center_at_periphery[i] << " "
		      << angular_deviation_just_after_first_periphery[i]  << " "
		      << sum_heading_delta[i] << " "
		      << sum_heading_delta_distance[i] << "\n";
	       }
	   }
       }
     if (with_v_opt)
       { // get the speed of state 2
	 for (int i = 1; i < number_states-1; i++)
	   {
	     if(state[i-1]==1 &&state[i]==2 && state[i+1]==0 && index_first_periphery[i]!=-1)
	       {
		 int bin_size=(index_first_periphery[i]-state_index_begin[i])/num_velocity_bins;
		 if(bin_size*2>num_velocity_bins) // at least 2 data points per bin
		   {
		     for (int j = 0; j < num_velocity_bins;j++)
		       {
			 ptr=speed+state_index_begin[i]+(j*bin_size);
			 cout << i << " " << state[i] << " " << angular_deviation_at_first_periphery[i] << " "<< j  << " " << mean(bin_size, ptr, -1.0) << '\n';
		       }
		   }
	       }
	   }
       }
     if (with_f_opt)
       { // get the speed of state 1
	 for (int i = 1; i < number_states-1; i++)
	   {
	     if(state[i-1]==0 &&state[i]==1 && state[i+1]==2)
	       {// the animal got the food and ran to the periphery
		 // potential rounding problems here
		 int bin_size=(state_index_end[i]-state_index_begin[i])/num_velocity_bins;
		 if(bin_size*2>num_velocity_bins) // at least 2 data points per bin
		   {
		     for (int j = 0; j < num_velocity_bins;j++)
		       {
			 ptr=speed+state_index_begin[i]+(j*bin_size);
			 cout << i << " " << state[i] << " " << j  << " " << mean(bin_size, ptr, -1.0) << '\n';
		       }
		   }
	       }
	   }
       }

     
     delete[] distance_travelled;
     delete[] time_sec;
     delete[] mean_speed;
     delete[] max_speed;
     delete[] max_speed_index;
     delete[] heading_to_nest_at_max_speed;
     delete[] final_angular_deviation;
     delete[] final_angular_deviation_from_nest;
     delete[] final_distance_from_the_nest;
     delete[] index_first_periphery;
     delete[] angular_deviation_at_first_periphery;
     delete[] distance_travelled_to_first_periphery;
     delete[] time_at_first_periphery;
     delete[] time_max_speed_before_periphery;
     delete[] max_speed_index_before_periphery;
     delete[] max_speed_before_periphery;
     delete[] x_at_first_periphery;
     delete[] y_at_first_periphery;
     delete[] heading_to_nest_at_max_speed_before_periphery;
     delete[] distance_begining_end;
     delete[] max_distance_from_center;
     delete[] angle_of_animal_to_center_at_periphery;
     delete[] angular_deviation_just_after_first_periphery;
     delete[] sum_heading_delta;
     delete[] sum_heading_delta_distance;
   }
 
 if(with_e_opt==true)
   {// print the number of error (2 not followed by 0)
     int number_errors=0;
     for (int i = 0; i < number_states-1; i++)
       {
	 if(state[i]==2&&state[i+1]!=0)
	   {
	     number_errors++;
	   }
       }
     cout << number_errors << '\n';
   }
 
 delete[] time;
 delete[] x;
 delete[] y;
 delete[] food;
 delete[] x_zones;
 delete[] y_zones;
 delete[] speed;
 delete[] distance_session;
 delete[] distance_from_nest;
 delete[] distance_from_center;
 delete[] heading;
 delete[] heading_diff;
 delete[] heading_to_nest;
 delete[] position_angle_of_animal_to_center;
 delete[] state;
 delete[] state_index_begin;
 delete[] state_index_end;
   }
 
