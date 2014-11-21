/****************************************************************************
Copyright (C) 2014 Kevin Allen
angular_head_mvt.cpp
Purpose: analyze angular head mvt

Author:Kevin Allen
Date:17.11.2014
****************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;

// structure to hold hiRate_event data
struct head_turn
{
  char type;
  double amplitude;
  int whl_index;
  int res_index;
  int trial;
};




/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  bool with_s_opt=false;
  bool with_l_opt=false;
  bool with_f_opt=false;
  bool with_t_opt=false;
  bool with_p_opt=false;
  bool with_T_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
  double smooth_hd=0;
  double min_frequency=0;
  double max_frequency=0;
  string trial_file_name;
  int print_samples=50;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "p:ls:fm:M:tT:")) != -1)
    {
      switch (opt)
	{
	case  's':
	  {
	    with_s_opt=true;
	    smooth_hd=atof(optarg);
	    break;
	  }
	case  'l':
	  {
	    with_l_opt=true;
	    break;
	  }
	case  'f':
	  {
	    with_f_opt=true;
	    break;
	  }
	case  'm':
	  {
	    min_frequency=atof(optarg);
	    break;
	  }
	case  'M':
	  {
	    max_frequency=atof(optarg);
	    break;
	  }
	case  't':
	  {
	    with_t_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
	    print_samples=atoi(optarg);
	    break;
	  }
	case 'T':
	  {
	    with_T_opt=true;
	    trial_file_name=optarg;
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
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << prog_name << ", detect certain angular head mvt in the whd file\n";
      cerr 	<< prog_name << " takes " << num_arg_needed << " arguments\n" 
		<<"whd_file px_per_cm res_sampling_rate res_sampling_rate_hz [-s <smoothing_hd>]\n" ;
      cerr << "example:" << prog_name << " ls97-07052014-0107.whd 10 20000 400" << "\n\n";
      cerr << "Option -s: to smooth the head direction, give the standard deviation of smoothing kernel (in whl samples)\n";
      cerr << "Option -l: print the original and linearized whd data\n";
      cerr << "Option -f: will filter the linearized hd data, use -m and -M to give min and max frequency of bandpass filter\n";
      cerr << "Option -t: will print the detected angular head turns\n";
      cerr << "Option -p: will print the path surrounding detected events, give the numper of samples to print before and after the detected event\n";
      cerr <<"option -T, will add trial number to most outputs\n";
      cerr << "you gave: \n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << i << " " << argv[i] << '\n';
	}
      return (1);
    }
  string whd_file_name;
  double px_per_cm;
  int res_sampling_rate;
  int res_samples_per_whl_sample;
  double whd_sampling_rate;
  double* x=NULL;
  double* y=NULL;
  double* hd=NULL;
  double* hd_lin=NULL;
  double* hd_lin_fil=NULL;
  double* amplitude;
  int* whl_index;
  head_turn* head_turns;
  int num_head_turns;
  int whd_lines;

  head_turn* ptr;
  double* ptrd;
  int window_size_peak=25; // 25 samples so 500 ms 
  int window_slide=5; // so 100 ms
  double peak_threshold=25;
  int num_ht;
  double normalize_path=0;

  int* start_trial;
  int* end_trial;
  int trial_lines;


  // read arguments
  whd_file_name =  argv[optind];
  sscanf(argv[optind+1], "%lf", &px_per_cm);
  sscanf(argv[optind+2], "%d", &res_sampling_rate);
  sscanf(argv[optind+3], "%d", &res_samples_per_whl_sample);
  whd_sampling_rate=(double)res_sampling_rate/res_samples_per_whl_sample;

  if (res_samples_per_whl_sample < 0)
    {
      cerr << prog_name << ": res_samples_per_whl_sample is smaller than 0\n";
      cerr << "res_samples_per_whl_sample: " << res_samples_per_whl_sample << "\n";
      return 1;
    }
 
 if (res_sampling_rate < 0)
    {
      cerr << prog_name << ": res_sampling_rate is smaller than 0\n";
      cerr << "res_sampling_rate: " << res_sampling_rate << "\n";
      return 1;
    }
 if(with_f_opt)
   {
     if(min_frequency>=max_frequency)
       {
	 cerr << prog_name << ": min_frequency is larger or equal to max_frequency\n";
	 cerr << "min_frequency: " << min_frequency << "\n";
	 cerr << "max_frequency: " << max_frequency << '\n';
	 cerr << "use -m and -M to set these variables.\n";
	 return 1;
       }
     if(max_frequency>whd_sampling_rate/2)
       {
	 cerr << prog_name << ": max_frequency is larger than whd_sampling_rate/2\n";
	 cerr << "max_frequency: " << max_frequency << "\n";
	 cerr << "whd_sampling_rate/2: " << whd_sampling_rate/2 << '\n';
	 return 1;
       }
   }
 
 // read whd file 
 if(! file_length(prog_name,whd_file_name,whd_lines))
   {
     return 1;
   }
 x = new double[whd_lines];
 y = new double[whd_lines];
 hd = new double [whd_lines];
 
 if(! read_three_columns_file(prog_name, whd_file_name, x, y,hd, whd_lines))
   {
     delete[] x;
     delete[] y;
     delete[] hd;
     return 1;
   }
 
 // read the trial file
 if(with_T_opt==true)
   {
     if(! file_length(prog_name,trial_file_name, trial_lines))
       {
	 delete[] x;
	 delete[] y;
	 delete[] hd;
	 return 1;
       }
      // get the data in the array res_data
      start_trial = new  int[trial_lines];
      end_trial = new int [trial_lines];
      if(! read_two_columns_file(prog_name, trial_file_name, start_trial, end_trial, trial_lines))
	{
	  delete[] x;
	  delete[] y;
	  delete[] hd;
	  delete[] start_trial;
	  delete[] end_trial;
	  return 1;
	}
   }
 else // if the option trial was not given, make an trial covering all session
   {
     trial_lines=1;
     start_trial = new  int[trial_lines];
     end_trial = new int [trial_lines];
     start_trial[0]= 0;
     end_trial[0] = (whd_lines+1)*res_samples_per_whl_sample;
       }
 
 hd_lin = new double[whd_lines];
 hd_lin_fil = new double[whd_lines];
 linearize_circular_data(hd,hd_lin,whd_lines,-1.0);

 for(int i = 0; i < whd_lines;i++)
   hd_lin_fil[i]=hd_lin[i];



 // from now on we use the hd_lin_fil array
 if(with_s_opt)
   { // smooth hd array
     smooth_double_gaussian(prog_name,hd_lin_fil,whd_lines,smooth_hd,-1.0);
   }

 // remove the -1.0 by interpolation to prevent artefacts
 linear_interpolation_minus_one(hd_lin_fil,whd_lines);
 
 // Does that make sense to filter for frequencies?
 if(with_f_opt) // filter the lin_hd_array
   {
     for(int i = 0; i < whd_lines;i++)
       hd_lin_fil[i]=hd_lin[i];
     band_pass_filter_one_channel_fftw(argv[0], hd_lin_fil, whd_lines,262144, (int)whd_sampling_rate, min_frequency, max_frequency);
   }

 // print original and linearized hd data
 if(with_l_opt)
   for (int i = 0; i < whd_lines;i++)
     cout << hd[i] << " "  << hd_lin[i] << " " << hd_lin_fil[i] << '\n';
 
 // detect peaks in the filtered signal, get the largest size possible
 num_head_turns=0;
 head_turns = new head_turn[whd_lines];
 amplitude = new double[whd_lines];
 whl_index = new int[whd_lines];
 
 // detect peaks
 detect_head_turns_peak(hd_lin_fil, whd_lines, window_size_peak, window_slide, peak_threshold, amplitude, whl_index,num_ht);
 // put them into the head_turns structure.
 ptr=head_turns+num_head_turns;
 for(int i =0; i < num_ht;i++)
   {
     ptr[i].type='p';
     ptr[i].amplitude=amplitude[i];
     ptr[i].whl_index=whl_index[i];
     ptr[i].res_index=(whl_index[i]*res_samples_per_whl_sample)+res_samples_per_whl_sample;
   }
 num_head_turns=num_head_turns+num_ht;
 
 // detect troughs
 detect_head_turns_trough(hd_lin_fil, whd_lines, window_size_peak, window_slide, peak_threshold, amplitude, whl_index,num_ht);
 ptr=head_turns+num_head_turns;
 for(int i =0; i < num_ht;i++)
   {
     ptr[i].type='t';
     ptr[i].amplitude=amplitude[i];
     ptr[i].whl_index=whl_index[i];
     ptr[i].res_index=(whl_index[i]*res_samples_per_whl_sample)+res_samples_per_whl_sample;
   }
 num_head_turns=num_head_turns+num_ht;


 // assign a trial to each detected mvt
 for(int i = 0; i < num_head_turns;i++)
   head_turns[i].trial=-1;
 for(int i = 0; i < num_head_turns;i++)
   {
     for(int j = 0; j < trial_lines;j++)
       {
	 if(head_turns[i].res_index>=start_trial[j]&&head_turns[i].res_index<end_trial[j])
	   {
	     head_turns[i].trial=j+1;
	     j=trial_lines;
	   }
       }
   }

 if(with_t_opt)
   {
     for(int i = 0; i < num_head_turns;i++)
       {
	 cout << i << " " 
	      << head_turns[i].type << " " 
	      << head_turns[i].amplitude << " " 
	      << head_turns[i].whl_index << " "
	      << head_turns[i].res_index ;
	 if(with_T_opt)
	   {
	     cout << head_turns[i].trial << '\n';
	   }
	 else
	   {
	     cout << '\n';
	   }
       }
   }
 
 if(with_p_opt)
   {
     for(int i = 0; i < num_head_turns;i++)
       {
	 
	 // normalise to peak or trough
	 if(head_turns[i].type=='p')
	   {
	     normalize_path=hd_lin_fil[head_turns[i].whl_index];
	   }
	 if(head_turns[i].type=='t')
	   {
	     normalize_path=hd_lin_fil[head_turns[i].whl_index];
	   }
	 ptrd=hd_lin_fil+head_turns[i].whl_index-print_samples;
	 for(int j =0; j < print_samples*2; j++)
	   {
	     if(j%2==0)
	       {
		 cout << i << " " ;
		 if(with_T_opt)
		   {
		     cout << head_turns[i].trial << " " ;
		   }
		 
		 cout << head_turns[i].type << " " << ((j-print_samples)*res_samples_per_whl_sample)/(double)res_sampling_rate*1000.00 << " " << ptrd[j]-normalize_path << '\n';
	       }
	   }
       }
   }


 delete[] x;
 delete[] y;
 delete[] hd;
 delete[] hd_lin;
 delete[] hd_lin_fil;
 delete[] head_turns;
 delete[] amplitude;
 delete[] whl_index;
 delete[] start_trial;
 delete[] end_trial;
 return (0);
}
