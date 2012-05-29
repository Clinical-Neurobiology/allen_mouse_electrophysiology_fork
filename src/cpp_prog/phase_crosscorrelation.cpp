/***********************************************************************
phase_stats
Purpose:plot the crosscorrelation map of two different oscillations
Arguments: [-i <file_with_intervals>] [-s smooth][-v][-n][-a] phase_intervals_1 phase_intervals_2 
Output: phase_1 phase_2 probability_of_2_at_1
Compile:g++ -Wall -g -o phase_crosscorrelation phase_crosscorrelation.cpp ../libelectro.a
Author:Kevin Allen
Date:10.11.2009
***************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <unistd.h> // gnu c library
#include <math.h>
#include "libelectro.h"
#include "../../config.h"

using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  // flags for options
  bool with_i_opt=false;
  bool with_s_opt=false;
  bool with_r_opt=false;
  bool with_n_opt=false;
  bool with_v_opt=false;
  bool with_a_opt=false;
  // variables necessary to get the option argument
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
  int smoothing_factor;
  int num_cycle_repetitions = 1;
  string interval_file_name; // list of intervals
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "i:s:r:nva")) != -1)
    {
      switch (opt)
	{
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 's':
	  {
	    with_s_opt=true;
	    smoothing_factor=atoi(optarg);
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
	    num_cycle_repetitions=atoi(optarg);
	    break;
	  }
	case 'n':
	  {
	    with_n_opt=true;
	    break;
	  }
	case 'v':
	  {
	    with_v_opt=true;
	    break;
	  }
	case 'a':
	  {
	    with_a_opt=true;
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
      cerr << prog_name<< "phase_one phase_two num_deg_per_bin_one num_deg_per_bin_two [-i <fileintervals>]\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.the.1 jc24-1404-0405.gam.1 10 10\n";
      cerr << '\n';
      cerr <<"option -i, then give the name of a file with a list of intervals\n"
	   <<"option -s, smooth the map\n"
	   <<"option -r, number of repetitions in the map\n"
	   <<"option -n, normalise so the peak of map = 1\n"
	   <<"option -v, will output a vector length for each phase_1 band\n"
	   <<"option -a, will output the autocorrelation of the crosscorrelation\n"
	   <<"file_interval is a list of intervals with one interval per line, two integers seperated by space\n\n"
	   <<"the phase file can have 2 or 5 int per lines\n";
      cerr << "output: phase_1 phase_2 prob_phase_2_at_phase_1\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  string phase_1_file_name;
  string phase_2_file_name; 
  int deg_per_bin_phase_1;
  int deg_per_bin_phase_2;
  phase_1_file_name = argv[optind];
  phase_2_file_name = argv[optind+1];
  sscanf(argv[optind+2], "%d", &deg_per_bin_phase_1);
  sscanf(argv[optind+3], "%d", &deg_per_bin_phase_2);

  
  // to store the phase data
  int* phase_1_1;
  int* phase_1_2;
  int* phase_1_3;
  int* phase_1_4;
  int* phase_1_5;
  int* phase_2_1;
  int* phase_2_2;
  int* phase_2_3;
  int* phase_2_4;
  int* phase_2_5;
  
  int* res;
  double* phase_1_res;
  double* phase_2_res;
  double* phase_for_vector;
  int num_for_vector;
  
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  
  int res_lines = 0; // for all the res looked at
  int phase_1_lines = 0; // for the phase_1_file
  int phase_2_lines = 0; // for the phase_2_file
  int interval_lines = 0; // for the interval file
  int phase_1_col = 0; //num columns in phase file
  int phase_2_col = 0;
  int steps_per_cycle_phase_1=360/deg_per_bin_phase_1;
  int steps_per_cycle_phase_2=360/deg_per_bin_phase_2;
  
  double* map;
  int map_size = steps_per_cycle_phase_1*num_cycle_repetitions*steps_per_cycle_phase_2*num_cycle_repetitions;
  double* auto_map;
  int auto_map_size;

  if ( 360%deg_per_bin_phase_1!=0 )
    {
      cerr << prog_name << ": 360%deg_per_bin_phase_2 != 0\n"
	   << deg_per_bin_phase_1 << ", you might want to change that\n";
      return 1; 
    }
  if ( 360%deg_per_bin_phase_2!=0 )
    {
      cerr << prog_name << ": 360%deg_per_bin_phase_2 != 0\n"
	   << deg_per_bin_phase_2 << ", you might want to change that\n";
      return 1; 
    }

  //////////////////////////////////////////////////////
  //////////// read the cycle data /////////////////////
  //////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////
  ////   read the first phase file in memory             /////
  ////////////////////////////////////////////////////////////
  if(! file_length(prog_name,phase_1_file_name, phase_1_lines))
    {
      return 1;
    }
  if (! file_num_columns(prog_name,phase_1_file_name,phase_1_col))
    {   
      return 1;
    }
  if (phase_1_col!=2&& phase_1_col!=5)
    {
      cerr << prog_name << " need cycle files with 2 or 5 columns, not " << phase_1_file_name << '\n';
      return 1;
    }
  if (phase_1_col==2)
    {
      
      // get the data in the array whl_data
      phase_1_1 = new int[phase_1_lines];
      phase_1_5 = new int[phase_1_lines];
      if(! read_two_columns_file(prog_name, phase_1_file_name, phase_1_1, phase_1_5, phase_1_lines))
	{
	  delete[] phase_1_1;
	  delete[] phase_1_5;
	  return 1;
	}
      // make sure the intervals are sorted chronologically
      if(! check_interval_chronology(prog_name,phase_1_lines,phase_1_1,phase_1_5))
	{
	  cerr << prog_name << ": problem with chronology of the phase 1\n"
	       << "consider using sort to sort your intervals \n";
	  delete[] phase_1_1;
	  delete[] phase_1_5;
	  return 1;
	}
    }
  if (phase_1_col==5)
    {
      // get the data in the array whl_data
      phase_1_1 = new int[phase_1_lines];
      phase_1_2 = new int[phase_1_lines];
      phase_1_3 = new int[phase_1_lines];
      phase_1_4 = new int[phase_1_lines];
      phase_1_5 = new int[phase_1_lines];
      if(! read_five_columns_file(prog_name, phase_1_file_name, phase_1_1, phase_1_2, phase_1_3, phase_1_4,phase_1_5, phase_1_lines))
	{
	  delete[] phase_1_1;
	  delete[] phase_1_2;
	  delete[] phase_1_3;
	  delete[] phase_1_4;
	  delete[] phase_1_5;
	  return 1;
	}
      // make sure the intervals are sorted chronologically
      if(!check_interval_chronology(prog_name,phase_1_lines,phase_1_1,phase_1_2,phase_1_3,phase_1_4,phase_1_5))
	{
	  cerr << prog_name << ": problem with chronology of the phase 1\n"
	       << "consider using sort to sort your cycles \n";
	  delete[] phase_1_1;
	  delete[] phase_1_2;
	  delete[] phase_1_3;
	  delete[] phase_1_4;
	  delete[] phase_1_5;
	  return 1;
	}
    }
  
  ////////////////////////////////////////////////////////////
  ////   read the second phase file in memory            /////
  ////////////////////////////////////////////////////////////
  if(! file_length(prog_name,phase_2_file_name, phase_2_lines))
    {
      return 1;
    }
  if (! file_num_columns(prog_name,phase_2_file_name,phase_2_col))
    {   
      return 1;
    }
  if (phase_2_col!=2&& phase_2_col!=5)
    {
      cerr << prog_name << " need cycle files with 2 or 5 columns, not " << phase_2_file_name << '\n';
      return 1;
    }
  if (phase_2_col==2)
    {
      
      // get the data in the array whl_data
      phase_2_1 = new int[phase_2_lines];
      phase_2_5 = new int[phase_2_lines];
      if(! read_two_columns_file(prog_name, phase_2_file_name, phase_2_1, phase_2_5, phase_2_lines))
	{
	  delete[] phase_2_1;
	  delete[] phase_2_5;
	  if (phase_1_col==2)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_5;
	    }
	  if (phase_1_col==5)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_2;
	      delete[] phase_1_3;
	      delete[] phase_1_4;
	      delete[] phase_1_5;
	    }
	  return 1;
	}
      // make sure the intervals are sorted chronologically
      if(! check_interval_chronology(prog_name,phase_2_lines,phase_2_1,phase_2_5))
	{
	  cerr << prog_name << ": problem with chronology of the phase 2\n"
	       << "consider using sort to sort your intervals \n";
	  delete[] phase_2_1;
	  delete[] phase_2_5;
	  	  if (phase_1_col==2)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_5;
	    }
	  if (phase_1_col==5)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_2;
	      delete[] phase_1_3;
	      delete[] phase_1_4;
	      delete[] phase_1_5;
	    }
	  return 1;
	}
    }
  if (phase_2_col==5)
    {
      // get the data in the array whl_data
      phase_2_1 = new int[phase_2_lines];
      phase_2_2 = new int[phase_2_lines];
      phase_2_3 = new int[phase_2_lines];
      phase_2_4 = new int[phase_2_lines];
      phase_2_5 = new int[phase_2_lines];
      if(! read_five_columns_file(prog_name, phase_2_file_name, phase_2_1, phase_2_2, phase_2_3, phase_2_4,phase_2_5, phase_2_lines))
	{
	  delete[] phase_2_1;
	  delete[] phase_2_2;
	  delete[] phase_2_3;
	  delete[] phase_2_4;
	  delete[] phase_2_5;
	  if (phase_1_col==2)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_5;
	    }
	  if (phase_1_col==5)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_2;
	      delete[] phase_1_3;
	      delete[] phase_1_4;
	      delete[] phase_1_5;
	    }
	  return 1;
	}
      // make sure the intervals are sorted chronologically
      if(!check_interval_chronology(prog_name,phase_2_lines,phase_2_1,phase_2_2,phase_2_3,phase_2_4,phase_2_5))
	{
	  cerr << prog_name << ": problem with chronology of the phase 2\n"
	       << "consider using sort to sort your cycles \n";
	  delete[] phase_2_1;
	  delete[] phase_2_2;
	  delete[] phase_2_3;
	  delete[] phase_2_4;
	  delete[] phase_2_5;
	  if (phase_1_col==2)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_5;
	    }
	  if (phase_1_col==5)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_2;
	      delete[] phase_1_3;
	      delete[] phase_1_4;
	      delete[] phase_1_5;
	    }
	  return 1;
	}
    }
  
  
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
	{
	  if (phase_1_col==2)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_5;
	    }
	  if (phase_1_col==5)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_2;
	      delete[] phase_1_3;
	      delete[] phase_1_4;
	      delete[] phase_1_5;
	    }
	  if (phase_2_col==2)
	    {
	      delete[] phase_2_1;
	      delete[] phase_2_5;
	    }
	  if (phase_2_col==5)
	    {
	      delete[] phase_2_1;
	      delete[] phase_2_2;
	      delete[] phase_2_3;
	      delete[] phase_2_4;
	      delete[] phase_2_5;
	    }
	  return 1;
	}
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  	  if (phase_1_col==2)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_5;
	    }
	  if (phase_1_col==5)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_2;
	      delete[] phase_1_3;
	      delete[] phase_1_4;
	      delete[] phase_1_5;
	    }
	  if (phase_2_col==2)
	    {
	      delete[] phase_2_1;
	      delete[] phase_2_5;
	    }
	  if (phase_2_col==5)
	    {
	      delete[] phase_2_1;
	      delete[] phase_2_2;
	      delete[] phase_2_3;
	      delete[] phase_2_4;
	      delete[] phase_2_5;
	    }
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
      // make sure the intervals are sorted chronologically
      if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
	{
	  cerr << prog_name << ": problem with chronology of the intervals\n"
	       << "consider using sort to sort your intervals \n";
	  if (phase_1_col==2)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_5;
	    }
	  if (phase_1_col==5)
	    {
	      delete[] phase_1_1;
	      delete[] phase_1_2;
	      delete[] phase_1_3;
	      delete[] phase_1_4;
	      delete[] phase_1_5;
	    }
	  if (phase_2_col==2)
	    {
	      delete[] phase_2_1;
	      delete[] phase_2_5;
	    }
	  if (phase_2_col==5)
	    {
	      delete[] phase_2_1;
	      delete[] phase_2_2;
	      delete[] phase_2_3;
	      delete[] phase_2_4;
	      delete[] phase_2_5;
	    }
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
    }
  
  // now get the res value for which you will need a phase_1_res and phase_2_res
  res_lines = phase_1_lines*steps_per_cycle_phase_1;
  res = new int [res_lines];
  phase_1_res = new double [res_lines];
  phase_2_res = new double [res_lines];
  

  // now calculate the res value for which we need a phase
  double deg;
  int index;
  for (int i = 0; i < phase_1_lines; i++)
    {
      for (int j = 0; j < steps_per_cycle_phase_1; j++)
	{
	  deg=(360/(double)steps_per_cycle_phase_1*j)+((double)deg_per_bin_phase_1/2);
	  index=i*steps_per_cycle_phase_1+j;
	  phase_2_res[index]=deg;
	  if (phase_1_col==2)
	    {
	      res[index]=(int)(phase_1_1[i]+(phase_1_5[i]-phase_1_1[i])/(double)360*deg);
	    }
	  if (phase_1_col==5)
	    {
	      if (deg<90)
		{
		  res[index]=(int)(phase_1_1[i]+(phase_1_2[i]-phase_1_1[i])/(double)90*deg);
		}
	      if (deg>=90&&deg<180)
		{
		  res[index]=(int)(phase_1_2[i]+(phase_1_3[i]-phase_1_2[i])/(double)90*(deg-90));
		}
	      if (deg>=180&&deg<270)
		{
		  res[index]=(int)(phase_1_3[i]+(phase_1_4[i]-phase_1_3[i])/(double)90*(deg-180));
		}
	      if (deg>=270&&deg<360)
		{
		  res[index]=(int)(phase_1_4[i]+(phase_1_5[i]-phase_1_4[i])/(double)90*(deg-270));
		}
	    }
	}
    }
  


  /// set the res value to -1 if not within the intervals
  if (with_i_opt)
    {
      // if there are intervals that are after the largest res[res_lines] value, remove them
      // we already know that the intervals are in chronological order so only the last will be removed
      int to_remove=0;
      for (int i = 0; i < interval_lines;i++)
	{
	  if (start_interval[i]>=res[res_lines-1] || end_interval[i]>=res[res_lines-1])
	    {
	      to_remove++;
	    }
	}
      if (to_remove>0)
	{
	  interval_lines=interval_lines-to_remove;
	  cerr << prog_name << ", number of intervals to remove " << to_remove << " " "\n";
	  cerr << "intervals left " << interval_lines << '\n';
	}
      
      
      // get the index in the res file for the beginning and end of interval
      start_interval_index = new int[interval_lines];
      end_interval_index = new int[interval_lines];
      res_index_for_intervals(prog_name, 
			      interval_lines,
			      start_interval,
			      end_interval, 
			      res_lines, 
			      res,
			      start_interval_index,
			      end_interval_index);
      
      set_res_outside_interval_to_minus_one(interval_lines,
					    start_interval_index,
					    end_interval_index,
					    res_lines,
					    res);
    }


  ////////////////////////////////////////////////////////////////////////
  /// get the phase of all the spikes                                  ///
  ////////////////////////////////////////////////////////////////////////
  if (phase_1_col==2)
    {  
      spike_phase(prog_name,
		  phase_1_1,
		  phase_1_5,
		  phase_1_lines,
		  res,
		  res_lines,
		  phase_1_res);
    }
  if (phase_1_col==5)
    {
      spike_phase(prog_name,
		  phase_1_1,
		  phase_1_2,
		  phase_1_3,
		  phase_1_4,
		  phase_1_5,
		  phase_1_lines,
		  res,
		  res_lines,
		  phase_1_res);
    }
  
  if (phase_2_col==2)
    {  
      spike_phase(prog_name,
		  phase_2_1,
		  phase_2_5,
		  phase_2_lines,
		  res,
		  res_lines,
		  phase_2_res);
    }
  if (phase_2_col==5)
    {
      spike_phase(prog_name,
		  phase_2_1,
		  phase_2_2,
		  phase_2_3,
		  phase_2_4,
		  phase_2_5,
		  phase_2_lines,
		  res,
		  res_lines,
		  phase_2_res);
    }
  
  ////////////// make a probability map ///////////////////////

  map = new double [map_size]; // contained many repetitions
  set_array_to_value(map,map_size,0);

  int x,y;
  for (int i = 0; i < res_lines; i++)
    {
      if ((phase_1_res[i]!=-1)&&(phase_2_res[i]!=-1))
	{
	  for (int j = 0; j < num_cycle_repetitions; j++)
	    {
	      for (int k = 0; k < num_cycle_repetitions; k++)
		{
		  x=(int)(phase_1_res[i]/deg_per_bin_phase_1)+steps_per_cycle_phase_1*j;
		  y=(int)(phase_2_res[i]/deg_per_bin_phase_2)+steps_per_cycle_phase_2*k;
		  map[steps_per_cycle_phase_1*num_cycle_repetitions*x+y]++;
		}
	    }
	}
    }
  
  if (with_s_opt)
    {
      smooth_double_gaussian(prog_name,map,steps_per_cycle_phase_1*num_cycle_repetitions,steps_per_cycle_phase_2*num_cycle_repetitions,smoothing_factor, -1.0);
    }

  if (with_n_opt)
    {
      normalize_max_to_1(prog_name,map,map_size);
    }
  
  if (with_v_opt==false && with_a_opt==false) // default behaviour, print map
    {
      for (int i = 0; i < steps_per_cycle_phase_1*num_cycle_repetitions; i++)
	{
	  for (int j = 0; j < steps_per_cycle_phase_2*num_cycle_repetitions; j++)
	    {
	      cout << i << " " << j << " " << map[steps_per_cycle_phase_1*num_cycle_repetitions*i+j] << '\n';
	    }
	}
    }
  if (with_a_opt==true) // print the autocorrelation map
    {
      auto_map_size = ((steps_per_cycle_phase_1*num_cycle_repetitions*2))*((steps_per_cycle_phase_2*num_cycle_repetitions*2));
      auto_map = new double [auto_map_size];
      create_spatial_autocorrelation_map(prog_name,map,auto_map,
					 steps_per_cycle_phase_1*num_cycle_repetitions,
					 steps_per_cycle_phase_2*num_cycle_repetitions,
					 ((steps_per_cycle_phase_1*num_cycle_repetitions*2)),
					 ((steps_per_cycle_phase_2*num_cycle_repetitions*2)),
					 20);

      for (int i = 0; i < ((steps_per_cycle_phase_1*num_cycle_repetitions*2)); i++)
	{
	  for (int j = 0; j <((steps_per_cycle_phase_2*num_cycle_repetitions*2)) ; j++)
	    {
	      cout << i << " " << j << " " << auto_map[(steps_per_cycle_phase_1*num_cycle_repetitions*2)*i+j] << '\n';
	    }
	}
      delete[] auto_map;
    }
  
  if (with_v_opt==true)
    {
      double min_deg, max_deg;
      // output the vector length for each phase_1 band
      phase_for_vector = new double[res_lines];
      for (int i = 0; i < steps_per_cycle_phase_1*num_cycle_repetitions;i++)
	{
	  num_for_vector=0;
	  min_deg=deg_per_bin_phase_1*i;
	  max_deg=deg_per_bin_phase_1*(i+1);
	  if (min_deg>=360)
	    {
	      min_deg=min_deg-360;
	      max_deg=max_deg-360;
	    }
	  for (int j = 0; j < res_lines;j++)
	    {
	      if (phase_1_res[j]>=min_deg && phase_1_res[j] < max_deg)
		{
		  phase_for_vector[num_for_vector]=degree_to_radian(phase_2_res[j]);
		  num_for_vector++;
		}
	    }
	  min_deg=deg_per_bin_phase_1*i;
	  max_deg=deg_per_bin_phase_1*(i+1);
	  cout << (int)((max_deg+min_deg)/2) << " " << mean_vector_length(prog_name,phase_for_vector,num_for_vector) << '\n';
	}      
    }


  

  ////////////////// free memory /////////////////////////////
  delete[] phase_1_1;
  delete[] phase_1_5;
  if (phase_1_col==5)
    {
      delete[] phase_1_2;
      delete[] phase_1_3;
      delete[] phase_1_4;
    }
  delete[] phase_2_1;
  delete[] phase_2_5;
  if (phase_2_col==5)
    {
      delete[] phase_2_2;
      delete[] phase_2_3;
      delete[] phase_2_4;
    }
  if (with_i_opt)
    {
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
    }
  if (with_v_opt)
    {
      delete[] phase_for_vector;
    }
  delete[] map;
  return 0;
}
