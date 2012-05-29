/*******************************************************************************
Copyright (C) 2010 Kevin Allen
spatio_temporal_field
Purpose:analysis of spatio-temporal map
Arguments: resfile clufile whl_lin phase_intervals cell_list_with_field_limits [-i <file_with_intervals>] [-s <smoothing_factor>] [-d <degree_per_bin>] [-r <repetition_of_cycle> ] [-f] [-m <how_many_divisions>][-z][-a][-c][-b][-e][-p] [-t<res_sampling_rate>]
Output: depends on the options
Compile:g++ -Wall -g -o spatio_temporal_field spatio_temporal_field.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:17-05-2009


********************************************************************************/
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
  // parce the arguments from the command line
  int num_arg_needed=5;
  int non_opt_arguments; // given by the user
  bool with_i_opt=false;
  bool with_s_opt=false;
  bool with_r_opt=false;
  bool with_m_opt=false;
  bool with_b_opt=false;
  bool with_f_opt=false;
  bool with_a_opt=false;
  bool with_z_opt=false;
  bool with_c_opt=false;
  bool with_d_opt=false; 
  bool with_e_opt=false;
  bool with_x_opt=false;
  bool with_p_opt=false;
  bool with_t_opt=false;
  bool with_n_opt=false;
  bool with_k_opt=false;
  string interval_file_name; //interval file name
  double smoothing_factor_opt;
  int deg_per_bin_opt;
  int repetitions;
  int num_field_divisions=4;
  int num_bins_x;
  int num_bins_phase_histo;
  int res_sampling_rate=20000; // in hz
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "nx:r:i:s:d:mfazcbep:t:k:")) != -1)
    {
      switch (opt)
	{
	case  'x':
	  {
	    with_x_opt=true;
	    num_bins_x=atoi(optarg);
	    break;
	  }
	case  'r':
	  {
	    with_r_opt=true;
	    repetitions=atoi(optarg);
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 's':
	  {
	    with_s_opt=true;
	    smoothing_factor_opt=atof(optarg);
	    break;
	  }
	case  't':
	  {
	    with_t_opt=true;
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case 'd':
	  {
	    with_d_opt=true;
	    deg_per_bin_opt=atoi(optarg);
	    break;
	  }
	case  'm':
	  {
	    with_m_opt=true;
	    break;
	  }
	case 'k':
	  {
	    with_k_opt=true;
	    num_field_divisions=atoi(optarg);
	    break;
	  }
	case 'f':
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case 'c':
	  {
	    with_c_opt=true;
	    break;
	  }
	case 'z':
	  {
	    with_z_opt=true;
	    break;
	  }
	case 'b':
	  {
	    with_b_opt=true;
	    break;
	  }
	case 'e':
	  {
	    with_e_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
	    num_bins_phase_histo = atoi(optarg);
	    break;
	  }
	case 'n':
	  {
	    with_n_opt=true;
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
      cerr << prog_name<< "resfile clufile whl_lin cycle_interval_file cell_field_limits" 
	   << "[-i <fileintervals>] [-s <smoothing_factor>][-f][-a] <\n";
      cerr <<"Here is an example: "<< prog_name 
	   << " jc24-1404-0405.res jc24-1404-0405.clu whl_lin cycle_interval_file cell_field_limits" << '\n';
      cerr << '\n';
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -s, then give the smoothing factor\n";
      cerr <<"option -d, then give the degrees per bin\n";
      cerr <<"option -r, then give the number of repetitions for cycle\n";
      cerr <<"option -x, give number of x bins\n";
      cerr <<"option -m, will print mean phase and vector length for parts of the field, give the number of division of field with option -k\n";
      cerr <<"option -f, will reverse the position, change direction of animal\n";
      cerr <<"option -a, will plot the action potentials\n";
      cerr <<"option -z, will plot the spatio-temporal map\n";
      cerr <<"option -b, will print the linear place field\n";
      cerr <<"option -c, will plot the best linear correlation\n";
      cerr <<"option -e, will print the linear-circular correlation\n";
      cerr <<"option -p, will plot an phase histo of the spikes within field, will do for one or more field divisions, give number of bins per cycle as opt arg, give the number of field divisions with option -k\n";
      cerr <<"option -t, then give the sampling rate of the res file\n";
      cerr <<"option -n, then normalize to 1 the phase histogram of the spikes within the field\n";
      cerr <<"option -h, then print the histogram for each portion of the field, give the number of division wanted\n";
      cerr <<"option -k, then give the number of field divisions\n";
      cerr <<"cell_field_limits is a file with 3 integer per line, clu_no start end\n"
	   <<"start and end are the beginning and end of the field in pixels\n"
	   <<"file_interfal is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cellno x phase firing_rate\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }

  string res_file_name = argv[optind];
  string clu_file_name = argv[optind+1];
  string whl_file_name = argv[optind+2];
  string cycle_file_name = argv[optind+3];
  string cell_file_name = argv[optind+4]; // for cell start end file
  double smoothing_factor;
  int deg_per_bin;
  int max_x = 100; // for each cell is rescaled for map
  int pixels_per_bin; 
  
  if (res_sampling_rate<=0)
    {
      cerr << prog_name << ": res_sampling_rate should be larger than 0\n";
      return(1);
    }
  if (with_s_opt == true)
    {smoothing_factor=smoothing_factor_opt;}
  else
    {smoothing_factor=1.5;}
  if (with_d_opt == true)
    {deg_per_bin= deg_per_bin_opt;}
  else
    {deg_per_bin=10;}
  if (with_r_opt == false)
    {repetitions =1;}
  if (with_x_opt== false)
    {num_bins_x=25;}
  if (max_x%num_bins_x!=0)
    {
      cerr << prog_name << "100 / num_bins_x is not an integer \n"
	   << "num_bins_x set to 25\n";
      num_bins_x=25;
    }

  if (with_k_opt==true)
    {
      if(num_field_divisions<=0)
	{
	  cerr << prog_name << ": num_field_division should be larger than 0\n";
	  return 1;
	}
    }

  pixels_per_bin=max_x/num_bins_x;
  
  // variables to store the data
  int* res;
  int* clu;
  double* x_whl;
  double* x_whl_cell;
  int* cells;
  double* start_pf; // start place field
  double* end_pf; // end place field
  double* x_spike;
  double* deg_spike;
  int* cycle_1;
  int* cycle_2;
  int* cycle_3;
  int* cycle_4;
  int* cycle_5;
  int cycle_file_num_columns;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  double* x_spike_cell;
  double* deg_spike_cell;
  double* deg_rot;
  int num_spikes_cell;
  
  int num_cells = 0; // from clu
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int cell_lines = 0;
  int cycle_lines = 0;
  int interval_lines = 0;


  // to store the map
  double* occ_histo;
  double* one_occ_histo;
  double* occ_map;
  double* one_occ_map;
  double* one_place_field;
  double* all_place_fields;
  double* phase_histo;
  double* one_phase_histo;
  int target_cell;

  // to calculate the size of the map
  int deg_per_cycle=360;
  int num_repetitions_phase_histo=2;
  int num_bins_y;
  int total_bins;
  double degrees_per_bin;
  // sampling rate variable
  int res_samples_per_whl_sample=512; // relative to res sampling
 
  double ms_per_sample = (double)res_samples_per_whl_sample/((double)res_sampling_rate/1000); 
  // 512 samples per frame, 20 samples per ms

  double pix_per_field_division; // with -m option
  double* mean_per_field_division;
  double* vector_length_per_field_division;
  
  double* time_per_division;
 //////////////////////////////////////////////////////////////
 /////////////// file loading section /////////////////////////
 //////////////////////////////////////////////////////////////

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
 if (res_lines != clu_lines -1)
   {
     cerr <<prog_name <<": problem with the length of " 
	  << res_file_name << " and " << clu_file_name <<'\n';
     delete[] res;
     delete[] clu;
     return 1;
   }

 ////////////////////////////////////////////////
 /////////////// read the whl file /////////////
 ////////////////////////////////////////////////
 if(! file_length(prog_name,whl_file_name, whl_lines))
   {
     delete[] res;
     delete[] clu;
     return 1;
   }
 x_whl = new double[whl_lines];
 x_whl_cell = new double [whl_lines];
 if(! read_one_column_file(prog_name, whl_file_name, x_whl, whl_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] x_whl;
     delete[] x_whl_cell;
     return 1;
   }
 
 ////////////////////////////////////////////////////////////
 //////////////// read the cell start end file     //////////
 ////////////////////////////////////////////////////////////
 if(! file_length(prog_name,cell_file_name, cell_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] x_whl_cell;
     delete[] x_whl;
     return 1;
   }
 cells = new  int[cell_lines];
 start_pf = new double[cell_lines];
 end_pf = new double[cell_lines];
 num_cells=cell_lines;
 if(! read_three_columns_file(prog_name, cell_file_name, cells, start_pf, end_pf, cell_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] x_whl_cell;
     delete[] x_whl;
     delete[] cells;
     delete[] start_pf;
     delete[] end_pf;
     return 1;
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
	 delete[] x_whl;
	 delete[] x_whl_cell;
	 delete[] cells;
	 delete[] start_pf;
	 delete[] end_pf;
	 return 1;
       }
     start_interval = new  int[interval_lines];
     end_interval = new int [interval_lines];
     if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] x_whl;
	 delete[] x_whl_cell;
	 delete[] cells;
	 delete[] start_interval;
	 delete[] end_interval;
	 delete[] start_pf;
	 delete[] end_pf;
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
     cerr << prog_name << ": problem with chronology of the intervals\n"
	  << "consider using sort to sort your intervals \n";
     delete[] res;
     delete[] clu;
     delete[] x_whl;
     delete[] x_whl_cell;
     delete[] cells;
     delete[] start_pf;
     delete[] end_pf;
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
 
 
 ////////////////////////////////////////////////////////////
 ////   cycle file in memory                         /////
 ////////////////////////////////////////////////////////////
 if(! file_length(prog_name,cycle_file_name, cycle_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] x_whl;
     delete[] x_whl_cell;
     delete[] cells;
     delete[] start_pf;
     delete[] end_pf;
     delete[] start_interval;
     delete[] start_interval_index;
     delete[] end_interval;
     delete[] end_interval_index;
     return 1;
   }
 if (! file_num_columns(prog_name,cycle_file_name,cycle_file_num_columns))
   {   
     delete[] res;
     delete[] clu;
     delete[] cells;
     delete[] start_interval;
     delete[] start_interval_index;
     delete[] end_interval;
     delete[] end_interval_index;
   }
 if (cycle_file_num_columns!=2&& cycle_file_num_columns!=5)
   {
     cerr << prog_name << " need cycle files with 2 or 5 columns, not " << cycle_file_num_columns << '\n';
     delete[] res;
     delete[] clu;
     delete[] cells;
     delete[] start_interval;
     delete[] start_interval_index;
     delete[] end_interval;
     delete[] end_interval_index;
     return 1;
   }
 if (cycle_file_num_columns==2)
   {
     
     // get the data in the array whl_data
     cycle_1 = new int[cycle_lines];
     cycle_5 = new int[cycle_lines];
     if(! read_two_columns_file(prog_name, cycle_file_name, cycle_1, cycle_5, cycle_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] cells;
	 delete[] start_interval;
	 delete[] end_interval;
	 delete[] start_interval_index;
	 delete[] end_interval_index;
	 delete[] cycle_1;
	 delete[] cycle_5;
	 return 1;
       }
     // make sure the intervals are sorted chronologically
     if(! check_interval_chronology(prog_name,cycle_lines,cycle_1,cycle_5))
       {
	 cerr << prog_name << ": problem with chronology of the cycles\n"
	      << "consider using sort to sort your intervals \n";
	 delete[] res;
	 delete[] clu;
	 delete[] cells;
	 delete[] start_interval;
	 delete[] end_interval;
	 delete[] start_interval_index;
	 delete[] end_interval_index;
	 delete[] cycle_1;
	 delete[] cycle_5;
	 return 1;
       }
   }
 if (cycle_file_num_columns==5)
   {
     // get the data in the array whl_data
     cycle_1 = new int[cycle_lines];
     cycle_2 = new int[cycle_lines];
     cycle_3 = new int[cycle_lines];
     cycle_4 = new int[cycle_lines];
     cycle_5 = new int[cycle_lines];
     if(! read_five_columns_file(prog_name, cycle_file_name, cycle_1, cycle_2, cycle_3, cycle_4,cycle_5, cycle_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] cells;
	 delete[] start_interval;
	 delete[] end_interval;
	 delete[] start_interval_index;
	 delete[] end_interval_index;
	 delete[] cycle_1;
	 delete[] cycle_2;
	 delete[] cycle_3;
	 delete[] cycle_4;
	 delete[] cycle_5;
	 return 1;
       }
     // make sure the intervals are sorted chronologically
     if(!check_interval_chronology(prog_name,cycle_lines,cycle_1,cycle_2,cycle_3,cycle_4,cycle_5))
       {
	 cerr << prog_name << ": problem with chronology of the cycles\n"
	      << "consider using sort to sort your cycles \n";
	 delete[] res;
	 delete[] clu;
	 delete[] cells;
	 delete[] start_interval;
	 delete[] end_interval;
	 delete[] start_interval_index;
	 delete[] end_interval_index;
	 delete[] cycle_1;
	 delete[] cycle_2;
	 delete[] cycle_3;
	 delete[] cycle_4;
	 delete[] cycle_5;
	 return 1;
       }
   } 
 ///////////////////////////////////////////////////////////////////////
 //// if using intervals, set the clu values outside intervals to -1 ////
 ///////////////////////////////////////////////////////////////////////
 if (with_i_opt==true)
   {
     set_res_outside_interval_to_minus_one(interval_lines,
					   start_interval_index,
					   end_interval_index,
					   res_lines,
					   res);
   }
 

 
 //////////////////////////////////////////////////////////
 ///          get the x position of every spikes        ///          
 //////////////////////////////////////////////////////////
 x_spike = new double[res_lines];
 spike_position(prog_name,
		x_whl,
		whl_lines,
		res,
		res_lines,
		x_spike,
		res_samples_per_whl_sample);
 
 
 /////////////////////////////////////////////////////////
 ///        get the phase of every spikes              ///
 /////////////////////////////////////////////////////////
 
 deg_spike = new double[res_lines];
 if (cycle_file_num_columns==2)
   {  spike_phase(prog_name,
		  cycle_1,
		  cycle_5,
		  cycle_lines,
		  res,
		  res_lines,
		  deg_spike);
   }
 if (cycle_file_num_columns==5)
   {
     spike_phase(prog_name,
		 cycle_1,
		 cycle_2,
		 cycle_3,
		 cycle_4,
		 cycle_5,
		 cycle_lines,
		 res,
		 res_lines,
		 deg_spike);
   }
 
 ///////////////////////////////////////////////////
 ////// calculate the size of the map //////////////
 ///////////////////////////////////////////////////
 // get the largest x in whl

 num_bins_y =(deg_per_cycle*repetitions)/deg_per_bin;
 total_bins = num_bins_x*num_bins_y;
 occ_histo = new double[num_bins_x * num_cells];
 occ_map =  new double[total_bins * num_cells];
 all_place_fields = new double[total_bins * num_cells];
 
 if (with_p_opt==true) // make the phase histo for the spikes 
                       // in the place field, 1 or more divisions
   {
     // memory for the histos of one field
     phase_histo = new double [num_bins_phase_histo*num_repetitions_phase_histo*num_field_divisions];
     time_per_division = new double [num_field_divisions];
     int bin_to_add;
     for(int i = 0; i < num_cells; i++)
       {     
	 target_cell = cells[i];
	 // keep only field values and scale to 0-100
	 for (int j = 0; j < whl_lines; j++)
	   {
	     if (x_whl[j]>start_pf[i]&&x_whl[j]<end_pf[i])
	       { x_whl_cell[j]=(x_whl[j]-start_pf[i])/(end_pf[i]-start_pf[i])*max_x;}
	     else
	       { x_whl_cell[j]=-1;}
	   }
	 // flip the whl file value
	  if(with_f_opt==true)
	   {
	     for (int j = 0; j < whl_lines; j++)
	       {
		 if (x_whl_cell[j]!=-1)
		   {
		     x_whl_cell[j]=max_x-x_whl_cell[j];
		   }
	       }
	   }
	  
	 // reset the spike position
	 spike_position(prog_name,
			x_whl_cell,
			whl_lines,
			res,
			res_lines,
			x_spike,
			res_samples_per_whl_sample);
	 
	 // make a phase histogram for that cell with the spikes with valid position
	 set_array_to_value(phase_histo,num_bins_phase_histo*num_repetitions_phase_histo*num_field_divisions,0);
	 degrees_per_bin=deg_per_cycle/num_bins_phase_histo;
	 for (int j = 0; j < res_lines; j++)
	   {
	     if (clu[j]==target_cell && x_spike[j] !=-1 && deg_spike[j]!=-1) // not the -1 (outside intervals of interest)
	       {
		 // each spike is considered once for each repetition
		 for (int r = 0; r < num_repetitions_phase_histo; r++)
		   {
		     // calculate which bin to add the spike
		     //                                      where in one graph                                         +   which repetition           
		     bin_to_add=(int) (deg_spike[j]/degrees_per_bin)+  num_bins_phase_histo*r  + 
				       // which portion of the field
		       (int)(x_spike[j]/(100/(double)num_field_divisions)) * num_bins_phase_histo*num_repetitions_phase_histo;
		     /*		     
		     cerr << "size: " << num_bins_phase_histo*num_repetitions_phase_histo*num_field_divisions 
			  << " band: " << (int)(x_spike[j]/(100/num_field_divisions))
			  << " one_div_with_repeat: " << num_bins_phase_histo*num_repetitions_phase_histo
			  << " phase bin: " <<  (int) (deg_spike[j]/ (deg_per_cycle/num_bins_phase_histo))+  num_bins_phase_histo*r 
						    <<  " index: "  << bin_to_add << " " << deg_spike[j] << " " << x_spike[j] << "\n";
		     */
		     assert(bin_to_add < num_bins_phase_histo*num_repetitions_phase_histo*num_field_divisions);
		     phase_histo[bin_to_add]++;
		   }
	       }
	   }

	 // get an occupancy map 
	 // set the map pointers
	 one_occ_histo = occ_histo;
	 // occ map
	 occupency_histogram(num_bins_x, // num of bins x
			     pixels_per_bin,
			     x_whl_cell, 
			     whl_lines, // num lines in whl data
			     one_occ_histo, // occupency map
			     ms_per_sample, // ms per sample for whl data
			     start_interval, // starts of the intervals in res value
			     end_interval, // ends of intervals in res value
			     interval_lines, // number of intervals
			     res_samples_per_whl_sample,
			     1); // because no repetition on the position axis

	 // check the time spent in each portion of the field
	 for (int j = 0; j < num_field_divisions; j++)
	   {
	     time_per_division[j]=0;
	     for (int k = j*num_bins_x/num_field_divisions; k < (j+1)*num_bins_x/num_field_divisions;k++)
	       {
		 time_per_division[j]+=one_occ_histo[k];
	       }
	     // now that we have the total time in that part of the field, adjust to firing rate
	     for (int k = 0; k < num_bins_phase_histo*num_repetitions_phase_histo;k++)
	       {
		 phase_histo[num_bins_phase_histo*num_repetitions_phase_histo*j+k]= phase_histo[num_bins_phase_histo*num_repetitions_phase_histo*j+k]/((time_per_division[j]/num_bins_phase_histo)/1000);
	       }
	   }
	 
	 if (with_s_opt)
	   {
	     /// smooth the histo
	     for (int j = 0; j < num_field_divisions; j++)
	       {
		 // pointer to individual histo
		 one_phase_histo=phase_histo+(num_bins_phase_histo*num_repetitions_phase_histo*j);
		 smooth_double_gaussian(prog_name,
					one_phase_histo,
					num_bins_phase_histo*num_repetitions_phase_histo,
					smoothing_factor,
					-1.0);
	       }
	   }
	 // normalize to 1
	 if(with_n_opt)
	   {
	     for (int j = 0; j < num_field_divisions; j++)
	       {
		 // pointer to individual histo
		 one_phase_histo=phase_histo+(num_bins_phase_histo*num_repetitions_phase_histo*j);
		 normalize_max_to_1(prog_name,one_phase_histo,num_bins_phase_histo*num_repetitions_phase_histo);
	       }
	   }
	 
	 // print the histo
	 for (int k = 0; k < num_field_divisions; k++)
	   {
	     // pointer to individual histo
	     one_phase_histo=phase_histo+(num_bins_phase_histo*num_repetitions_phase_histo*k);
	     
	     for (int j = 0 ; j < num_bins_phase_histo*num_repetitions_phase_histo; j++)
	       {
		 cout << target_cell << "_" << start_pf[i]  << ' ' << k 
		      << ' ' << (deg_per_cycle/num_bins_phase_histo)*j << " " << one_phase_histo[j] << '\n';
	       }
	   }
       }
     delete[] time_per_division;
     delete[] phase_histo;
   }
 ///////////////////////////////////////////////////////
 /////// do the spatio-temporal map for each cell //////
 ///////////////////////////////////////////////////////
 if (with_z_opt==true) // we want to do spatio-temporal maps
   {
     
     for(int i = 0; i < num_cells; i++)
       {     
	 target_cell = cells[i];
	 // keep only field values and scale to 0-100
	 for (int j = 0; j < whl_lines; j++)
	   {
	     if (x_whl[j]>start_pf[i]&&x_whl[j]<end_pf[i])
	       { x_whl_cell[j]=(x_whl[j]-start_pf[i])/(end_pf[i]-start_pf[i])*max_x;}
	     else
	       { x_whl_cell[j]=-1;}
	   }
	 // flip the whl file value
	  if(with_f_opt==true)
	   {
	     for (int j = 0; j < whl_lines; j++)
	       {
		 if (x_whl_cell[j]!=-1)
		   {
		     x_whl_cell[j]=max_x-x_whl_cell[j];
		   }
	       }
	   }
	  
	 // reset the spike position
	 spike_position(prog_name,
			x_whl_cell,
			whl_lines,
			res,
			res_lines,
			x_spike,
			res_samples_per_whl_sample);
	 // set the map pointers
	 one_occ_histo = occ_histo + (num_bins_x*i);
	 one_occ_map = occ_map + (total_bins*i);
	 one_place_field = all_place_fields + (i*total_bins);
	 // occ map
	 occupency_histogram(num_bins_x, // num of bins x
			     pixels_per_bin,
			     x_whl_cell, 
			     whl_lines, // num lines in whl data
			     one_occ_histo, // occupency map
			     ms_per_sample, // ms per sample for whl data
			     start_interval, // starts of the intervals in res value
			     end_interval, // ends of intervals in res value
			     interval_lines, // number of intervals
			     res_samples_per_whl_sample,
			     1); // because no repetition on the position axis
	 	 
	 // then make the 2d occ_map, by dividing the time in occ_histo across degrees
	 for (int x = 0 ; x < num_bins_x; x++)
	   {
	     for (int y = 0; y < num_bins_y; y++)
	       {
		 if  (occ_histo[x] != -1)
		   {one_occ_map[(x*num_bins_y) + y] = one_occ_histo[x]/(num_bins_y/repetitions);}
		 else
		   {one_occ_map[(x*num_bins_y) + y] = -1;}
	       }
	   }
	
	 // smooth the occ map
	 smooth_double_gaussian(prog_name,one_occ_map, num_bins_x, num_bins_y, smoothing_factor, -1.0);
	 // make spatio_temporal map
	 create_spatio_temporal_map(num_bins_x,
				    num_bins_y, 
				    pixels_per_bin,
				    deg_per_bin,
				    x_spike, 
				    deg_spike,
				    clu,
				    res_lines,
				    target_cell,
				    one_occ_map,
				    one_place_field,
				    repetitions);
	 smooth_double_gaussian(prog_name,
				one_place_field, 
				num_bins_x, 
				num_bins_y, 
				smoothing_factor, 
				-1.0);
     	 for(int x = 0; x < num_bins_x; x++)
	   {
	     for(int y = 0; y < num_bins_y; y++)
	       {
		 cout << target_cell << "_" << start_pf[i] << ' '
		      << x << ' ' 
		      << y << ' '
		      << one_place_field[((x*num_bins_y) + y)] << '\n'; 
	       }
	   }
       }
   }
 if(with_m_opt == true)
   {
     // calculate the mean phase and vector length of spikes depending on the position within the field
     pix_per_field_division=max_x/num_field_divisions;
     mean_per_field_division = new double [num_field_divisions];
     vector_length_per_field_division = new double [num_field_divisions];
     for(int i = 0; i < num_cells; i++)
       {  
	 target_cell = cells[i];
	 // keep only field values and scale to 0-100
	 for (int j = 0; j < whl_lines; j++)
	   {
	     if (x_whl[j]>start_pf[i]&&x_whl[j]<end_pf[i])
	       { 
		 x_whl_cell[j]=(x_whl[j]-start_pf[i])/(end_pf[i]-start_pf[i])*max_x;
	       }
	     else
	       { x_whl_cell[j]=-1;}
	   }
	 
	 // flip the whl file value
	  if(with_f_opt==true)
	   {
	     for (int j = 0; j < whl_lines; j++)
	       {
		 if (x_whl_cell[j]!=-1)
		   {
		     x_whl_cell[j]=max_x-x_whl_cell[j];
		   }
	       }
	   }
	  // reset the spike position
	  spike_position(prog_name,
			x_whl_cell,
			whl_lines,
			res,
			res_lines,
			x_spike,
			res_samples_per_whl_sample);

	  get_mean_phase_in_position_bands(prog_name,
					   target_cell,
					   clu,
					   deg_spike,
					   x_spike,
					   res_lines,
					   num_field_divisions,
					   mean_per_field_division,
					   pix_per_field_division);
	  
	  get_vector_length_in_position_bands(prog_name,
					     target_cell,
					     clu,
					     deg_spike,
					     x_spike,
					     res_lines,
					     num_field_divisions,
					     vector_length_per_field_division,
					     pix_per_field_division);
	  
	  for (int j = 0; j < num_field_divisions; j++)
	    {
	      cout << target_cell << "_" << start_pf[i] << ' ' << j << " " << mean_per_field_division[j] << " " << vector_length_per_field_division[j] << '\n';
	    }
       }
     delete[] mean_per_field_division;
     delete[] vector_length_per_field_division;
   }

 
 if(with_a_opt == true || with_c_opt == true)
   {
     for(int i = 0; i < num_cells; i++)
       {  
	 
	 target_cell = cells[i];
	 // keep only field values and scale to 0-100
	 for (int j = 0; j < whl_lines; j++)
	   {
	     if (x_whl[j]>start_pf[i]&&x_whl[j]<end_pf[i])
	       { x_whl_cell[j]=(x_whl[j]-start_pf[i])/(end_pf[i]-start_pf[i])*max_x;}
	     else
	       { x_whl_cell[j]=-1;}
	   }
	 // flip the whl file value
	  if(with_f_opt==true)
	   {
	     for (int j = 0; j < whl_lines; j++)
	       {
		 if (x_whl_cell[j]!=-1)
		   {
		     x_whl_cell[j]=max_x-x_whl_cell[j];
		   }
	       }
	   }
	  // reset the spike position
	  spike_position(prog_name,
			 x_whl_cell,
			whl_lines,
			res,
			res_lines,
			x_spike,
			res_samples_per_whl_sample);
	 // get the spikes from that field
	 x_spike_cell = new double [res_lines];
	 deg_spike_cell = new double [res_lines];
	 deg_rot = new double [res_lines];
	 num_spikes_cell = 0;
	 for (int j = 0; j < res_lines; j++)
	   {
	     if (clu[j] == target_cell && x_spike[j] != -1 && deg_spike[j] !=-1 )
	       {
		 x_spike_cell[num_spikes_cell] = x_spike[j];
		 deg_spike_cell[num_spikes_cell] = deg_spike[j];
		 num_spikes_cell++;
	       }
	   }
	 // rotate by 10 deg band and do a correlation
	 int deg_rotation = 30;
	 int num_rotations = 360/deg_rotation;
	 int best_rotation = 0;
	 double r;
	 double best_r=0;
	 int actual_rotation;
	 for (int j = 0; j < num_rotations; j++)
	   {
	     actual_rotation=deg_rotation*j;
	     for (int h = 0; h < num_spikes_cell; h++)
	       {
		 
		 if (deg_spike_cell[h]< actual_rotation)
		   {
		     deg_rot[h]=deg_spike_cell[h]+360;
		   }
		 else
		   {
		     deg_rot[h]=deg_spike_cell[h];
		   }
	       }
	     
	     r=correlation (prog_name,x_spike_cell,deg_rot,num_spikes_cell,-1);
	     if (sqrt(r*r)>sqrt(best_r*best_r))
	       {
		 best_r=r;
		 best_rotation=actual_rotation;
	       }
	   }
	 
	 if (with_a_opt==true)
	   {
	     actual_rotation=best_rotation;
	     for (int h = 0; h < num_spikes_cell; h++)
	       {
		 
		 if (deg_spike_cell[h]< actual_rotation)
		   {
		     deg_rot[h]=deg_spike_cell[h]+360;
		   }
		 else
		   {
		     deg_rot[h]=deg_spike_cell[h];
		   }
		 cout << target_cell << "_" << start_pf[i] << " " << x_spike_cell[h] << " " << deg_rot[h] << '\n';
	       }
	   }
	 if (with_c_opt==true)
	   {
	     cout <<  target_cell << "_" << start_pf[i] << " " << best_r << " " <<  best_rotation << '\n';
	   }

	     delete[] x_spike_cell;
	     delete[] deg_spike_cell;
	     delete[] deg_rot;
	   }
   }
 // print the linear-circular correlation
 if (with_e_opt == true)
   { 
     double* results = new double [6];
     for(int i = 0; i < num_cells; i++)
       {     
	 target_cell = cells[i];
	 // keep only field values and scale to 0-100
	 for (int j = 0; j < whl_lines; j++)
	   {
	     if (x_whl[j]>start_pf[i]&&x_whl[j]<end_pf[i])
	       { x_whl_cell[j]=(x_whl[j]-start_pf[i])/(end_pf[i]-start_pf[i])*max_x;}
	     else
	       { x_whl_cell[j]=-1;}
	   }
	 // flip the whl file value
	 if(with_f_opt==true)
	   {
	     for (int j = 0; j < whl_lines; j++)
	       {
		 if (x_whl_cell[j]!=-1)
		   {
		     x_whl_cell[j]=max_x-x_whl_cell[j];
		   }
	       }
	   }
	 
	 // reset the spike position
	 spike_position(prog_name,
			x_whl_cell,
			whl_lines,
			res,
			res_lines,
			x_spike,
			res_samples_per_whl_sample);

	 
	 linear_circular_correlation_one_cell(prog_name,
					      x_spike, // linear data
					      deg_spike, // in degrees
					      clu, // clu id 
					      res_lines, // total number of spikes
					      target_cell, // cell id
					      -1,
					      results); // array of  6
	 cout << target_cell << "_" << start_pf[i]  << ' ' 
	      << results[0] << " " 
	      << results[1] << " " 
	      << results[2] << " " 
	      << results[3] << "\n";
       }
     delete[] results;
     
   }



 // print the firing rate map (linear place fields)
 if (with_b_opt == true)
   {
     for(int i = 0; i < num_cells; i++)
       {     
	 target_cell = cells[i];
	 // keep only field values and scale to 0-100
	 for (int j = 0; j < whl_lines; j++)
	   {
	     if (x_whl[j]>start_pf[i]&&x_whl[j]<end_pf[i])
	       { x_whl_cell[j]=(x_whl[j]-start_pf[i])/(end_pf[i]-start_pf[i])*max_x;}
	     else
	       { x_whl_cell[j]=-1;}
	   }
	 // flip the whl file value, if needed
	 if(with_f_opt==true)
	   {
	     for (int j = 0; j < whl_lines; j++)
	       {
		 if (x_whl_cell[j]!=-1)
		   {
		     x_whl_cell[j]=max_x-x_whl_cell[j];
		   }
	       }
	   }
	 
	 // reset the spike position, to the new whl file value
	 spike_position(prog_name,
			x_whl_cell,
			whl_lines,
			res,
			res_lines,
			x_spike,
			res_samples_per_whl_sample);
	 // set the map pointers
	 one_occ_histo = occ_histo + (num_bins_x*i);
	 one_place_field = all_place_fields + (i*total_bins);
	 
	 // occ map
	 occupency_histogram(num_bins_x, // num of bins x
			     pixels_per_bin,
			     x_whl_cell, 
			     whl_lines, // num lines in whl data
			     one_occ_histo, // occupency map
			     ms_per_sample, // ms per sample for whl data
			     start_interval, // starts of the intervals in res value
			     end_interval, // ends of intervals in res value
			     interval_lines, // number of intervals
			     res_samples_per_whl_sample,
			     1); // because no repetition on the position axis
	 // smooth occupensy map
	 smooth_double_gaussian(prog_name,
				one_occ_histo,
				num_bins_x,
				smoothing_factor,
				-1.0);
	 
	 create_place_field_linear(num_bins_x,
				   pixels_per_bin,
				   x_spike, 
				   clu,
				   res_lines,
				   target_cell,
				   one_occ_histo,
				   one_place_field,
				   1);
	 /// smooth the place field
	 smooth_double_gaussian(prog_name,
				one_place_field, 
				num_bins_x,
				smoothing_factor,
				-1.0);

	 for(int x = 0; x < num_bins_x; x++)
	   {
	     cout << target_cell << "_" << start_pf[i]  << ' '
		  << x << ' ' 
		  << one_place_field[x] << '\n';
	   }
       }

   }



  delete[] res; 
  delete[] clu;
  delete[] x_whl;
  delete[] x_whl_cell;
  delete[] x_spike;
  delete[] deg_spike;
  delete[] cells;
  delete[] start_pf;
  delete[] end_pf;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  delete[] occ_map;
  delete[] occ_histo;
  delete[] all_place_fields;
  delete[] cycle_1;
  delete[] cycle_5;
  if (cycle_file_num_columns==5)
    {
      delete[] cycle_2;
      delete[] cycle_3;
      delete[] cycle_4;
    }
 

   return 0;
}
