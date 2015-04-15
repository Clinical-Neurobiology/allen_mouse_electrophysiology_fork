/**************************************************************
Program to assess the first and second interspike intervals
during time windows with different number of spikes.

The idea comes from Alonso and Klink 1993.


// with -n option
find spikes for which there was no spikes in the x preceeding ms
look at how many spikes fall in the next y ms (detection window) to get an estimate of the cell instantaneous firing rate
if the detection window has at least 3 spikes, calculate the first and second inter spike interval

// with -s option
find detection windows with 3 spikes, calculate the first and second isi
check how far back was the previous spike, the mean first and second isi
the mean first and second isi will be reported for different bins according
to the time since the last spike 

Date:2015
***************************************************************/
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
  // parce the arguments from the command line
  int num_arg_needed=4; // required
  int non_opt_arguments; // given by the user
  char *prog_name=argv[0];
  bool with_c_opt=false; // flag
  bool with_i_opt=false; // flag
  bool with_n_opt=false; // flag
  bool with_s_opt=false; // flag
  string cell_file_name;
  string interval_file_name;
  double no_spike_window_ms=100.0;
  int opt; // to get the option
  
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "c:i:n:s")) != -1)
    {
      switch (opt)
	{
	case  'c': // cell list
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
	  }
	case 'i': // intervals
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'n': // no spike window
	  {
	    with_n_opt=true;
	    no_spike_window_ms=atof(optarg);
	    break;
	  }
	case 's': // with calculation of the distance to previous spike
	  {
	    with_s_opt=true;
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
      cerr << prog_name
	   << " [-c <file_cell_list>][-i <fileintervals>] resfile clufile detection_window_ms sampling_rate\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu 100 20000" << '\n';
      cerr << '\n';
      cerr <<"Option -c, then give the name of a file containing a list of cells\n";
      cerr <<"Option -i, then give the name of a file containing intervals\n";
      cerr <<"Option -n, work with a no-spike window in front of the detection window\n";
      cerr <<"Option -s, will output first and second isi for burst of 3 spikes according to the distance to previous spike\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n"
	   <<"file_interval is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cellno time count\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }

  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  int no_spike_window_res=0;
  double detection_window_ms;
  int detection_window_res;
  int sampling_rate;

  sscanf(argv[optind+2], "%lf", &detection_window_ms);
  sscanf(argv[optind+3], "%d", &sampling_rate);
  detection_window_res=(int)(detection_window_ms*(double)sampling_rate)/1000;

  if(with_n_opt)
    no_spike_window_res=(int)(no_spike_window_ms*(double)sampling_rate)/1000;

  if (sampling_rate<1)
    {
      cerr << prog_name << ": sampling_rate is smaller than 1\n";
      return(1);
    }

  if(with_n_opt==true&&with_s_opt==true)
    {
      cerr << prog_name << ": it is either -n or -s, not both at the same time\n";
      return(1);
    }


  // to get data form the files
  int* res;
  int* clu;
  int* cells; // store the clu no for pairs
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int cell_lines = 0;
  int interval_lines = 0;
  int num_cells = 0; // from the clu file first line

  // variables to use with -n option
  int max_num_spikes=6;
  double* first_isi; // mean of the first isi
  double* second_isi; // mean of the second isi
  int* count; // num_events with a given number of emitted spikes
  double* one_first_isi;
  double* one_second_isi;
  int* one_count;

  // variables to use with -s option
  int number_detection_spikes=3;
  double distance_min_ms [5] = {10,50,100,200,500}; // distance from 3 spike burst to previous spike
  double distance_max_ms [5] = {50,100,200,500,20000000};
  double distance_min_res[5];
  double distance_max_res[5];
  int num_distance_bins=5;


  /////////////////////////////////////////////
  //////////////// read the res file//////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,res_file_name, res_lines))
    {
      return 1;
    }
  res = new int [res_lines];
  if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
    {
      delete[] res;
      return 1;
   }
  ////////////////////////////////////////////
  //////////////// read the clu file//////////
  ////////////////////////////////////////////
  if(! file_length(prog_name, clu_file_name, clu_lines))
    {
      delete[] res;
     return 1;
    }
  
  clu = new int[clu_lines-1];
  if(! read_clu_file(prog_name, clu_file_name, clu, clu_lines, num_cells))
    {
      delete[] res;
      delete[] clu;
     return 1;
    }
  ////////////////  check for length of clu and res files ///////////////
  if (res_lines != clu_lines -1)
    {
      cerr <<prog_name <<": problem with the length of " 
	   << res_file_name << " and " << clu_file_name <<'\n';
      delete[] res;
      delete[] clu;
      return 1;
   }
  ////////////////////////////////////////////////////////////
  //////////////// read the cell list file if needed//////////
  ////////////////////////////////////////////////////////////
  if (with_c_opt==true)
    {
      if(! file_length(prog_name,cell_file_name,cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name,cell_file_name, cells, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  return 1;
	}
    }
  else // if the option cell list was not given, just create a list of all the cells in clu file
    {
      cell_lines = num_cells;
      cells = new int[cell_lines];
      for (int i = 0; i < num_cells; i++)
	{
	  cells[i]=i+1; // from 1 to num_cells
	}
    }
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
    }
  else // if the option interval was not given, make an interval covering all session
    {
      interval_lines=1;
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      start_interval[0]= 0;
      end_interval[0] = res[res_lines-1] + 1; // get the largest res value and add 1 to analys all spikes
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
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



  if(with_n_opt)
    {
      int size=cell_lines*max_num_spikes-1;
      first_isi = new double[size]; // mean of the first isi
      second_isi = new double[size]; // mean of the second isi
      count= new int [size];
      //////////////////////////////////////////////
      /// for every cell find the cofiring events///
      //////////////////////////////////////////////
      int plus_ptr;
      for (int i = 0; i < cell_lines; i++)
	{
	  // pointer to the data from this cell
	  plus_ptr = ((max_num_spikes-1)*i);
	  one_first_isi=first_isi+plus_ptr;
	  one_second_isi=second_isi+plus_ptr;
	  one_count=count+plus_ptr;
	  repetitive_firing_interspike_intervals(cells[i], // cell of interest
						 clu,
						 res, 
						 res_lines,
						 one_first_isi,
						 one_second_isi,
						 one_count,
						 max_num_spikes,
						 no_spike_window_res,
						 detection_window_res,
						 start_interval_index,
						 end_interval_index,
						 interval_lines,
						 sampling_rate);
	  
	  
	  for(int j = 0; j < max_num_spikes-1;j++)
	    {
	      cout << cells[i] << " "
		   << j+1 << " "
		   << one_count[j]  << " "
		   << one_first_isi[j] << " " 
		   << one_second_isi[j] << "\n";
	    }
	}
      delete[] first_isi;
      delete[] second_isi;
      delete[] count;
    }

  if(with_s_opt)
    {
      for(int i = 0; i < num_distance_bins;i++)
	{
	  distance_min_res[i]=distance_min_ms[i]*sampling_rate/1000;
	  distance_max_res[i]=distance_max_ms[i]*sampling_rate/1000;
	}
      int size=cell_lines*num_distance_bins;
      first_isi = new double[size]; // mean of the first isi
      second_isi = new double[size]; // mean of the second isi
      count= new int [size];

      int plus_ptr;
      for (int i = 0; i < cell_lines; i++)
	{
	  // pointer to the data from this cell
	  plus_ptr =num_distance_bins*i;
	  one_first_isi=first_isi+plus_ptr;
	  one_second_isi=second_isi+plus_ptr;
	  one_count=count+plus_ptr;
	  
	  adaptative_interspike_interval_distance_to_spike(cells[i], // cell of interest
							   clu,
							   res, 
							   res_lines,
							   one_first_isi,
							   one_second_isi,
							   one_count,
							   number_detection_spikes,
							   num_distance_bins,
							   distance_min_res,
							   distance_max_res,
							   detection_window_res,
							   start_interval_index,
							   end_interval_index,
							   interval_lines,
							   sampling_rate);

	  

	  
	  
	  for(int j = 0; j < num_distance_bins;j++)
	    {
	      cout << cells[i] << " "
		   << distance_min_ms[j] << " "
		   << distance_max_ms[j] << " "
		   << one_count[j]  << " "
		   << one_first_isi[j] << " " 
		   << one_second_isi[j] << "\n";
	    }
	}
      
      delete[] first_isi;
      delete[] second_isi;
      delete[] count;
    }




  ////////////////// free memory /////////////////////////////
  delete[] res;
  delete[] clu;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  return 0;
}
