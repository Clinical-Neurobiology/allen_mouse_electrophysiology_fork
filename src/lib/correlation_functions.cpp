/*****************************************************************
File containing functions to do auto or cros correlation 
******************************************************************/
#include <assert.h>
#include <iostream>
#include "libelectro.h"
#include <stdlib.h>  
using namespace std;
void print_auto(int clu_no,
		int*histo,
		int histo_size,
		double res_per_bin)
{
  /* print autocorrelations to terminal */
  double start=0-(res_per_bin*histo_size/2);
  for (int i = 0; i < histo_size; i++)
    {
      cout << clu_no << " " << start+res_per_bin*i << " " << histo[i] << '\n';
    }
}
void print_auto(int clu_no,
		double*histo,
		int histo_size,
		double res_per_bin)
{
  /* print autocorrelations to terminal */
  double start=0-(res_per_bin*histo_size/2);
  for (int i = 0; i < histo_size; i++)
    {
      cout << clu_no << " " << start+res_per_bin*i << " " << histo[i] << '\n';
    }
}
void normalization_histogram(int *histo,
			     double *normalized_histo,
			     int histo_size)
{
  /* normalize histogram to maximum value = 1 */
  int max=0;
  for (int i = 0 ; i < histo_size; i++)
    {
      if (histo[i] > max)
	{max=histo[i];}
    }
  for (int i = 0 ; i < histo_size; i++)
    {
      normalized_histo[i]=(double)histo[i]/(double)max;
    }
}
void normalization_histogram(double *histo,
			     double *normalized_histo,
			     int histo_size)
{
  /* normalize histogram to maximum value = 1 */
  double max=0;
  for (int i = 0 ; i < histo_size; i++)
    {
      if (histo[i] > max)
	{max=histo[i];}
    }
  for (int i = 0 ; i < histo_size; i++)
    {
      normalized_histo[i]=histo[i]/max;
    }
}
void normalization_histogram(double *histo,
			     int histo_size)
{
  /* normalize histogram to maximum value = 1 */
  double max=0;
  for (int i = 0 ; i < histo_size; i++)
    {
      if (histo[i] > max)
	{max=histo[i];}
    }
  for (int i = 0 ; i < histo_size; i++)
    {
      histo[i]=histo[i]/max;
    }
}
double cofiring(string prog_name,
		int clu1,
		int clu2,
		int* res,
		int* clu,
		int res_lines,
		int window_size, // res value
		int *start_interval_index,
		int* end_interval_index,
		int interval_lines)
{
  /* calculate the number of cofiring events between two cells */
  double cofiring;
  int half_window=window_size/2;
  cofiring=0;
  for(int inter = 0; inter < interval_lines; inter++) ///every interval 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes in int
	{
	  // if cell1[i] fires
	  if (clu[j] == clu1)
	    {
	      // check if there is a spike from cell2[i] in the window_size_res
	      // check backwark, within the interval and within the time window_size_res
	      for (int k = j-1; (k >= start_interval_index[inter]) && (res[k] > res[j] - half_window); k--)
		{
		  if (clu[k] == clu2)
		    {
		      cofiring++;
		    }
		}
	      // check forward
	      // check forward within the interval and within the time window_size_res
	      for (int k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + half_window); k++)
		{
		  if (clu[k] == clu2)
		    {
		      cofiring++;
		    }
		}
	    }
	}      
    }
  return cofiring;
}
void print_cofiring_events(string prog_name,int clu1,int clu2,int* res,int* clu, int res_lines,int window_size,int* start_interval, int* end_interval,int *start_interval_index,int* end_interval_index,int interval_lines,int sampling_rate)
{
  /* print each cofiring event between two cells 
     time is in ms and consider only the valid time in the intervals
   */
  
  int past_valid_time_res=0;
  int half_window=window_size/2;
  for(int inter = 0; inter < interval_lines; inter++) ///every interval 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes in int
	{
	  // if cell1[i] fires
	  if (clu[j] == clu1)
	    {
	      // check if there is a spike from cell2[i] in the window_size_res
	      // check backwark, within the interval and within the time window_size_res
	      for (int k = j-1; (k >= start_interval_index[inter]) && (res[k] > res[j] - half_window); k--)
		{
		  if (clu[k] == clu2)
		    { // print the time that is mid point between the two spikes
		      cout << clu1 << " " << clu2 << " " << double(res[k]+(res[j]-res[k])/2 - start_interval[inter] + past_valid_time_res) /20.0 << '\n';
		    }
		}
	      // check forward
	      // check forward within the interval and within the time window_size_res
	      for (int k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + half_window); k++)
		{
		  if (clu[k] == clu2)
		    {
		      cout << clu1 << " " << clu2 << " " << double(res[j]+(res[k]-res[j])/2 - start_interval[inter] + past_valid_time_res) /20.0   << '\n';
		    }
		}
	    }
	}      
      past_valid_time_res=past_valid_time_res+end_interval[inter]-start_interval[inter];
    }
  return;
}





double anti_cofiring(string prog_name,
		     int clu1,
		     int clu2,
		     int* res,
		     int* clu,
		     int res_lines,
		     int window_size, // res value
		     int *start_interval_index,
		     int* end_interval_index,
		     int interval_lines)
{
  // calculate the number of anti-cofiring events between two cells 
  // number of time that cell1 or cell2 fires without the other cell
  /* return the (cofiring-non_cofiring)/(cofiring+non_cofiring) */
  bool cofi;
  double anti_cofiring;
  int half_window=window_size/2;
  anti_cofiring=0;
  for(int inter = 0; inter < interval_lines; inter++) ///every interval 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes in int
	{
	  // if cell1[i] fires
	  if (clu[j] == clu1)
	    {
	      cofi=false;
	      // check if there is a spike from cell2[i] in the window_size_res
	      // check backwark, within the interval and within the time window_size_res
	      for (int k = j; (k >= start_interval_index[inter]) && (res[k] > res[j] - half_window); k--)
		{
		  if (clu[k] == clu2)
		    {
		      cofi=true;
		    }
		}
	      // check forward
	      // check forward within the interval and within the time window_size_res
	      for (int k = j; k < end_interval_index[inter] && (res[k] < res[j] + half_window); k++)
		{
		  if (clu[k] == clu2)
		    {
		      cofi=true;
		    }
		}
	      if (cofi==false)
		{
		  anti_cofiring++;
		}
	    }
	  // if cell2[i] fires
	  if (clu[j] == clu2)
	    {
	      cofi=false;
	      // check if there is a spike from cell1[i] in the window_size_res
	      // check backwark, within the interval and within the time window_size_res
	      for (int k = j; (k >= start_interval_index[inter]) && (res[k] > res[j] - half_window); k--)
		{
		  if (clu[k] == clu1)
		    {
		      cofi=true;
		    }
		}
	      // check forward
	      // check forward within the interval and within the time window_size_res
	      for (int k = j; k < end_interval_index[inter] && (res[k] < res[j] + half_window); k++)
		{
		  if (clu[k] == clu1)
		    {
		      cofi=true;
		    }
		}
	      if (cofi==false)
		{
		  anti_cofiring++;
		}
	    }
	}      
    }
  return anti_cofiring;
}


double cofiring_probability(string prog_name,
			    int clu1,
			    int clu2,
			    int* res,
			    int* clu,
			    int res_lines,
			    int window_size, // res value
			    int *start_interval_index,
			    int* end_interval_index,
			    int interval_lines)
{
  /* calculate the probability that of having a spike of cell 2 when cell 1 fires */
  double cofiring;
  double num_events;
  int half_window=window_size/2;
  cofiring=0;
  num_events=0;
  for(int inter = 0; inter < interval_lines; inter++) ///every interval 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes in int
	{
	  // if cell1[i] fires
	  if (clu[j] == clu1)
	    {
	      num_events++;
	      // check if there is a spike from cell2[i] in the window_size_res
	      // check backwark, within the interval and within the time window_size_res
	      for (int k = j; (k >= start_interval_index[inter]) && (res[k] > res[j] - half_window); k--)
		{
		  if (clu[k] == clu2)
		    {
		      cofiring++;
		    }
		}
	      // check forward
	      // check forward within the interval and within the time window_size_res
	      for (int k = j; k < end_interval_index[inter] && (res[k] < res[j] + half_window); k++)
		{
		  if (clu[k] == clu2)
		    {
		      cofiring++;
		    }
		}
	    }
	}      
    }
  if (num_events==0)
    {
      return 0;
    }
  else
    {
      return cofiring/num_events;
    }
}
double cofiring_probability_both_cells(string prog_name,
				       int clu1,
				       int clu2,
				       int* res,
				       int* clu,
				       int res_lines,
				       int window_size, // res value
				       int *start_interval_index,
				       int* end_interval_index,
				       int interval_lines)
{
  /* return the (cofiring-non_cofiring)/(cofiring+non_cofiring) */
  bool cofi;
  double cofiring;
  double non_cofiring;
  int half_window=window_size/2;
  cofiring=0;
  non_cofiring=0;
  for(int inter = 0; inter < interval_lines; inter++) ///every interval 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes in int
	{
	  // if cell1[i] fires
	  if (clu[j+1] == clu1)
	    {
	      cofi=false;
	      // check if there is a spike from cell2[i] in the window_size_res
	      // check backwark, within the interval and within the time window_size_res
	      for (int k = j; (k >= start_interval_index[inter]) && (res[k] > res[j] - half_window); k--)
		{
		  if (clu[k+1] == clu2)
		    {
		      cofi=true;
		    }
		}
	      // check forward
	      // check forward within the interval and within the time window_size_res
	      for (int k = j; k < end_interval_index[inter] && (res[k] < res[j] + half_window); k++)
		{
		  if (clu[k+1] == clu2)
		    {
		      cofi=true;
		    }
		}
	      if (cofi==true)
		{
		  cofiring++;
		}
	      else
		{
		  non_cofiring++;
		}
	    }
	  // if cell2[i] fires
	  if (clu[j+1] == clu2)
	    {
	      cofi=false;
	      // check if there is a spike from cell1[i] in the window_size_res
	      // check backwark, within the interval and within the time window_size_res
	      for (int k = j; (k >= start_interval_index[inter]) && (res[k] > res[j] - half_window); k--)
		{
		  if (clu[k+1] == clu1)
		    {
		      cofi=true;
		    }
		}
	      // check forward
	      // check forward within the interval and within the time window_size_res
	      for (int k = j; k < end_interval_index[inter] && (res[k] < res[j] + half_window); k++)
		{
		  if (clu[k+1] == clu1)
		    {
		      cofi=true;
		    }
		}
	      if (cofi==true)
		{
		  cofiring++;
		}
	      else
		{
		  non_cofiring++;
		}
	    }
	}      
    }
  if (non_cofiring==0&&cofiring==0)
    {
      return 0;
    }
  else
    {
      return (cofiring-non_cofiring)/(cofiring+non_cofiring);
    }
}

bool instantaneous_firing_rate(string prog_name,
			       int* res,
			       int* clu,
			       int res_lines,
			       int window_size,
			       double* firing_rate,
			       int* start_interval_index,
			       int* end_interval_index,
			       int interval_lines,
			       int sampling_rate_res)
{
  /* return the instatenous firing rate of each spike cells for different intervals */
  if (window_size%2!=0)
    {
      cerr << "window_size needs to be an even number\n";
      cerr << prog_name << " function instantaneous_firing_rate";
      return false;
    }
  int k;
  int num_spikes_backward;
  int num_spikes_forward;
  int num_spikes;
  double window_sec=(double)window_size/sampling_rate_res;
  set_array_to_value(firing_rate,res_lines,-1.0);
  /// for every interval
  for(int inter = 0; inter < interval_lines; inter++) 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes within interval
	{
	  num_spikes_backward=0; // count that spike
	  num_spikes_forward=0;
	  // check backwark for spikes of same cell
	  for (k = j-1; (res[k] > res[j] - window_size/2) &&(k>=0); k--)
	    {
	      if (clu[k] == clu[j])
		{
		  num_spikes_backward++;
		}
	    }
	  // check forward
	  for (k = j+1;(res[k] < res[j] + window_size/2)&&(k<res_lines); k++)
	    {
	      if (clu[k] == clu[j])
		{
		  num_spikes_forward++;
		}
	    }
	  num_spikes=num_spikes_backward+num_spikes_forward;
	  if (num_spikes>100)
	    {
	      cerr << "there is a fucking bug in instantaneous_firing_rate function\n";
	      cerr <<num_spikes_backward << " " << num_spikes_forward << " "  << num_spikes << " " << firing_rate[j] << '\n';
	      firing_rate[j]=0;
	    }
	  firing_rate[j]=num_spikes/window_sec;
	}
    }
    
  return true;
}

int number_valid_windows(string prog_name,
			 int* res,
			 int res_lines,
			 int* start_interval_index,
			 int* end_interval_index,
			 int interval_lines,
			 int window_size_res)
{
  int win = 0;
  int diff;
  for (int i = 0; i < interval_lines;i++)
    {
      assert(start_interval_index[i]<res_lines);
      assert(end_interval_index[i]<=res_lines);
      diff=res[end_interval_index[i]-1]-res[start_interval_index[i]];
      win=win+diff/window_size_res;
    }
  return win;
}

bool  number_spikes_per_cell_in_windows(string prog_name,
					int* res,
					int* clu,
					int res_lines,
					int window_size_res,
					int * cell_list,
					int number_cells,
					double* firing_rate_in_windows,
					int firing_rate_in_windows_lines,
					int* start_interval_index,
					int* end_interval_index,
					int interval_lines,
					int& num_valid_windows)
{
  // returns an array with the number of valid spikes in a array of time windows
  // the function works only on the intervals given
 
  // WARNING: the res value should not be set to -1 before using this function //
 
  // tested for number of spike included against firing_rate -a.

  int win=0;
  int start_win, end_win, start_win_index,res_index;
  int num_windows=firing_rate_in_windows_lines/number_cells;
  double* pt;
  set_array_to_value (firing_rate_in_windows,firing_rate_in_windows_lines,0);
  
  // we do it cell by cell
  for (int i = 0; i < number_cells; i++)
    {
      // get a pointer to store fr of that cell
      pt=firing_rate_in_windows+(i*num_windows);
      win=0;

      // loop for each interval
      for (int j = 0; j < interval_lines;j++)
	{
	  
	  // set the first window at the beginning of interval
	  start_win_index=start_interval_index[j];
	  start_win=res[start_interval_index[j]];
	  end_win=start_win+window_size_res;

	  if(end_interval_index[j]==res_lines)
	    {
	      end_interval_index[j]=end_interval_index[j]-1;
	    }

	  // as long as the beginning of the window is within the interval
	  // warning: the end of window might be after the end of interval, 
	  // but the spike occurring after the end of the interval won't be added
	  while(start_win<res[end_interval_index[j]])
	    {
	      // get number of spikes that fall in window and interval
	      res_index=start_win_index;
	      while (res[res_index]<end_win&&res[res_index]<res[end_interval_index[j]])
		{
		  if(clu[res_index]==cell_list[i])
		    {
		      pt[win]++;
		    }
		  res_index++; //next res value
		}
	      // move to the next window
	      start_win=end_win;
	      end_win=start_win+window_size_res;
	      start_win_index=res_index;
	      win++;
	    }
	}
    }
  num_valid_windows=win;
  return true;
}

bool  number_spikes_per_cell_in_windows(string prog_name,
					int* res,
					int* clu,
					int res_lines,
					int window_size_res,
					int * cell_list,
					int number_cells,
					double* firing_rate_in_windows,
					int firing_rate_in_windows_lines,
					int* start_interval_index,
					int* end_interval_index,
					int interval_lines,
					int& num_valid_windows,
					int* res_time_per_window)
{
  // returns an array with the number of valid spikes in a array of time windows
  // the function works only on the intervals given
 
  // WARNING: the res value should not be set to -1 before using this function //
 
  // tested for number of spike included against firing_rate -a.

  int win=0;
  int start_win, end_win, start_win_index,res_index;
  int num_windows=firing_rate_in_windows_lines/number_cells;
  double* pt;
  int* pt_time;
  set_array_to_value (firing_rate_in_windows,firing_rate_in_windows_lines,0);
  set_array_to_value (res_time_per_window,firing_rate_in_windows_lines,-1);
  
  // we do it cell by cell
  for (int i = 0; i < number_cells; i++)
    {
      // get a pointer to store fr of that cell
      pt=firing_rate_in_windows+(i*num_windows);
      pt_time=res_time_per_window+(i*num_windows);
      win=0;

      // loop for each interval
      for (int j = 0; j < interval_lines;j++)
	{
	  
	  // set the first window at the beginning of interval
	  start_win_index=start_interval_index[j];
	  start_win=res[start_interval_index[j]];
	  end_win=start_win+window_size_res;

	  if(end_interval_index[j]==res_lines)
	    {
	      end_interval_index[j]=end_interval_index[j]-1;
	    }

	  // as long as the beginning of the window is within the interval
	  // warning: the end of window might be after the end of interval, 
	  // but the spike occurring after the end of the interval won't be added
	  while(start_win<res[end_interval_index[j]])
	    {
	      // get number of spikes that fall in window and interval
	      res_index=start_win_index;
	      while (res[res_index]<end_win&&res[res_index]<res[end_interval_index[j]])
		{
		  if(clu[res_index]==cell_list[i])
		    {
		      pt[win]++;
		    }
		  res_index++; //next res value
		}
	      
	      pt_time[win]=start_win+(end_win-start_win)/2;

	      // move to the next window
	      start_win=end_win;
	      end_win=start_win+window_size_res;
	      start_win_index=res_index;
	      win++;
	    }
	}
    }
  num_valid_windows=win;
  return true;
}

bool  firing_rate_per_cells_time_windows(string prog_name, 
					 int* res, 
					 int* clu, 
					 int res_lines, 
					 int bin_size_res, 
					 double kernel_sd_res, 
					 int * cell_list, 
					 int number_cells, 
					 double* firing_rate_in_bins, 
					 double* time_of_bin,
					 int firing_rate_in_bins_lines,
					 int& num_valid_bins,
					 int* start_interval,
					 int* end_interval,
					 int* start_interval_index,
					 int* end_interval_index,
					 int interval_lines,
					 int res_sampling_rate)
{
  /*
    To get an estimate of local spike density of
    each cell i as a function of time bin t,
    spike trains were convolved with Gaussian kernels 
    and binned at x ms
    
    Similar to what Durstewitz seems to do
    
    calculate local spike density at each ms and then integrate it for 
  */

  
  int res_per_data_point_to_fft=20;
  int win=0;
  int start_bin, end_bin;
  int num_bins=firing_rate_in_bins_lines/number_cells;
  double* pt;
  double* pt_time;
  double* local_spike_density; // each time point get local spike density from convol.
  double* kernel;
  double* padded_kernel;
  double* spike_array;
  int lsp_start;
  int lsp_end;
  int num_standard_deviations_in_kernel=5;
  set_array_to_value (firing_rate_in_bins,firing_rate_in_bins_lines,0);
  set_array_to_value (time_of_bin,firing_rate_in_bins_lines,-1);
  int max_res=find_max(res_lines,res);
  
  // create a gaussian kernel for convolution
  int kernel_size=((int)((kernel_sd_res/res_per_data_point_to_fft)*num_standard_deviations_in_kernel*2))+1;
  if (kernel_size%2!=1) // should be an odd number
    {
      kernel_size++;
    }
  kernel=new double [kernel_size];
  gaussian_kernel(prog_name,
		  kernel,
		  kernel_size,
		  kernel_sd_res/res_per_data_point_to_fft);
  
  // find the size of array use for the fft
  int size_for_fft=2; // 
  while(size_for_fft< (max_res/res_per_data_point_to_fft) + kernel_size)
    {
      size_for_fft=size_for_fft*2;
    }
  local_spike_density = new double[size_for_fft]; // array for all samples
  padded_kernel= new double[size_for_fft];
  spike_array = new double[size_for_fft];
  
  set_array_to_value(padded_kernel,size_for_fft,0);
  set_array_to_value(spike_array,size_for_fft,0);
  // shift kernel so that peak is at position 0
  for (int i = 0; i < kernel_size; i++)
    {
      if(i<kernel_size/2)
	padded_kernel[size_for_fft-(kernel_size/2)+i]=kernel[i];
      else
	padded_kernel[i-(kernel_size/2)]=kernel[i];
    }
  
  // we do it cell by cell
  for (int i = 0; i < number_cells; i++)
    {
      // get the spikes in local spike density array
      set_array_to_value(spike_array,max_res/res_per_data_point_to_fft,0);
      for (int j = 0; j < res_lines;j++)
  	{
	  if(clu[j]==cell_list[i]&&res[j]!=-1)
	    spike_array[res[j]/res_per_data_point_to_fft]=1;
	}
  
      // do the convolution of local_spike_density with padded_kernel    
      convolution(spike_array,
       		  padded_kernel,
		  size_for_fft,
		  1,
		  local_spike_density); // one data point each 20 res value
      
      // get pointers for the data of this cell
      pt=firing_rate_in_bins+(i*num_bins);
      pt_time=time_of_bin+(i*num_bins);
      win=0;
	  
      // loop for each interval
      for (int j = 0; j < interval_lines;j++)
 	{
	  start_bin=start_interval[j];
	  end_bin=start_bin+bin_size_res;
	  while(end_bin<end_interval[j]) // all the bin needs to be in interval
	    {
	      // integrate for each bin the local spike density
	      lsp_start=start_bin/res_per_data_point_to_fft;
	      lsp_end=end_bin/res_per_data_point_to_fft;
	      for(int k = lsp_start;k<lsp_end;k++)
		{
		  pt[win]+=local_spike_density[k];
		}
	      pt[win]=pt[win]*(res_sampling_rate/bin_size_res); // Hz
	      pt_time[win]=(double)(start_bin+(end_bin-start_bin)/2)/res_sampling_rate; //Sec
	      win++;
	      start_bin=end_bin;
	      end_bin=start_bin+bin_size_res;
	    }
	}
    }
  
  num_valid_bins=win;
  delete[] local_spike_density;
  delete[] kernel;
  delete[] padded_kernel;
  delete[] spike_array;
  return true;
}




bool  number_spikes_per_cell_in_windows(string prog_name,
				       int* res,
				       int* clu,
				       int res_lines,
				       int window_size_res,
				       int * cell_list,
				       int number_cells,
				       double* firing_rate_in_windows,
					int firing_rate_in_windows_lines)
{
  // returns an array with the firing rate of the cell list in a list of window
  // the function works only on the intervals given

  // will start at beginning of res until the end
  int num_windows=firing_rate_in_windows_lines/number_cells;
  double* pt;
  set_array_to_value (firing_rate_in_windows,firing_rate_in_windows_lines,0);
  
  // we do it cell by cell
  for (int i = 0; i < number_cells; i++)
    {
      // get a pointer to store fr of that cell
      pt=firing_rate_in_windows+(i*num_windows);
      // loop for all res values
      for (int j = 0; j < res_lines;j++)
	{
	  if (clu[j]==cell_list[i]&&res[j]!=-1)
	    {
	      pt[res[j]/window_size_res]++;
	    }
	}
    }
  return true;
}


void autocorrelation(int clu_no, // cell of interest
		     int* clu,  
		     int* res, 
		     int res_lines,
		     int* histo, // pointer to one histogram
		     int histo_size, // histo_size
		     int window_size) // size of the window_size in res value
{
  /* calculate the autocorreltation of a cell */
  for (int i = 0 ; i < histo_size; i++)
    {
      histo[i]=0;
    }
  
  if (histo_size%2!=0)
    {
      cerr << "function void autocorrelation() \n"
	   << "histo_size should divide by 2\n"
	   << "was "<< histo_size << "\n"  
	   << "no autocorrelation was made \n";
      return;
    }

  if (histo_size<=0)
    {
      cerr << "function void autocorrelation() \n"
	   << "histo_size <= 0\n"
	   << "no autocorrelation was made \n";
      return;
    }
  // autocorrelation for all the data
  int time_diff;
  int index, k;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (double)(max - min)/histo_size; // bin_size
  // set to 0
  for (int j = 0; j < res_lines; j++)
    {
      if (clu[j] == clu_no)
	{
	  // check if there is a spike from the same cell in the window_size
	  // check backwark
	  for (k = j-1; (res[k] > res[j] - window_size/2) &&(k>=0); k--)
	    {
	      if (clu[k] == clu_no)
		{
		  time_diff = res[j] - res[k];
		  index = (int)(time_diff/interval + histo_size/2);
		  assert (index >= 0 && index < histo_size);
		  histo[index]++;

		}
	    }
	  // check forward
	  for (k = j+1;(res[k] < res[j] + window_size/2)&&(k<res_lines); k++)
	    {
	      if (clu[k] == clu_no)
		{
		  time_diff = res[j] - res[k];
		  index =(int)( time_diff/interval + histo_size/2);
		  assert (index >= 0 && index < histo_size);
		  histo[index]++;
		}
	    }
	}
    }
}
int autocorrelation(int clu_no, // cell of interest
		    int* clu,  
		    int* res, 
		    int res_lines,
		    double* histo, // pointer to one histogram
		    int histo_size, // histo_size
		    int window_size, // size of the window_size in res value
		    int* start_interval_index,
		    int* end_interval_index,
		    int interval_lines)
{
  /* caculates the autocorrelation of a cell within intervals, return total number of counts in autocorrelation */
  int count=0;
  int time_diff;
  int index,k;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (double)(max - min)/histo_size; // bin_size
  
  // set to 0
  for (int i = 0 ; i < histo_size; i++)
    {
      histo[i]=0;
    }
   /// for every interval
  for(int inter = 0; inter < interval_lines; inter++) 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes within interval
	{
	  // if cell of interest fires
	  if (clu[j] == clu_no)
	    {
	      count++;
	      // check if there is a spike from the same cell in the window_size
	      // check backwark
	      for (k = j-1; (k >= start_interval_index[inter]) && (res[k] > res[j] - window_size/2); k--)
		{
		  if (clu[k] == clu_no)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		}
	      // check forward
	      for (k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + window_size/2); k++)
		{
		  if (clu[k] == clu_no)
		    {
		      time_diff = res[k] - res[j];
		      index =(int)( time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		}
	    }
	}
    }
  return count;
 }
int autocorrelation(int clu_no, int* clu, int* res, int res_lines, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines,bool only_first_spike)
{
/* caculates the autocorrelation of a cell within intervals, return total number of counts in autocorrelation */
  int count=0;
  int time_diff;
  int index,k;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (double)(max - min)/histo_size; // bin_size

  // set to 0
  for (int i = 0 ; i < histo_size; i++)
    {
      histo[i]=0;
    }
   /// for every interval
  for(int inter = 0; inter < interval_lines; inter++) 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes within interval
	{
	  // if cell of interest fires
	  if (clu[j] == clu_no)
	    {
	      count++;
	      // check if there is a spike from the same cell in the window_size
	      // check backwark
	      for (k = j-1; (k >= start_interval_index[inter]) && (res[k] > res[j] - window_size/2); k--)
		{
		  if (clu[k] == clu_no)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		      if(only_first_spike)
			k=-1; // end search for spike backward
		    }
		}
	      // check forward
	      for (k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + window_size/2); k++)
		{
		  if (clu[k] == clu_no)
		    {
		      time_diff = res[k] - res[j];
		      index =(int)( time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		      if(only_first_spike)
			k=end_interval_index[inter]; // end the search forward
		    }
		}
	    }
	}
    }
  return count;
}



int repetitive_firing_interspike_intervals(int clu_no, int* clu, int* res, int res_lines, double* fisi, double* sisi, int* count, int max_num_spikes, int no_spike_window_res, int detection_window_res, int* start_interval_index, int* end_interval_index, int interval_lines,int sampling_rate)
{
  // get the first and second inter spike intervals for spikes that occured after a period without spike (no_spike_window_res)
  // do it seperately for spikes that were followed by different number of spikes within a given interval (detection_window_res)

  /*

 ------------ no spike window
             | reference spike
             ++++++++++++++++++++++ detection window
                  |       |    |    additional 3 spikes within the detection window
   */ 
  
  
  set_array_to_value (fisi, max_num_spikes-1,0);
  set_array_to_value (sisi, max_num_spikes-1,0);
  set_array_to_value (count, max_num_spikes-1,0);

  bool no_spike_empty=false;
  int k,spike_count,spike_count_detection_window;
  int f = 0;
  int s= 0;
  int second_spike_time=0 ; // first and second isi for a given reference spike
  spike_count=0;
  /// for every interval
  for(int inter = 0; inter < interval_lines; inter++) 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes within interval
	{
	  // if cell of interest fires and we have a valid period to check that the cell was silent before
	  if (clu[j] == clu_no && res[j] - res[start_interval_index[inter]]>no_spike_window_res)
	    {
	      spike_count++;
	      // check if the no spike window is empty
	      // check backwark from the spike
	      no_spike_empty=true;
	      k=j-1;
	      while (k >= start_interval_index[inter] && (res[k] > res[j] - no_spike_window_res))
		{
		  if(clu[k]==clu_no)
		    {
		      no_spike_empty=false;
		      k=start_interval_index[inter];// end while loop here
		    }
		  k--;
		}

	      if(no_spike_empty==true)
		{ // check how many spikes of this cell in the detection window
		  spike_count_detection_window=1; // start at 1 because of the reference spike
		  for (k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + detection_window_res); k++)
		    {
		      if (clu[k] == clu_no)
			{
			  spike_count_detection_window++;
			  if(spike_count_detection_window==2)
			    {
			      second_spike_time=res[k];
			      f=res[k]-res[j];
			    }
			  if(spike_count_detection_window==3)
			    {
			      s=res[k]-second_spike_time;
			    }
			}
		    }
		}

	      if(no_spike_empty==true)
		{
		  if(spike_count_detection_window==1)
		    { // we only have a reference spike, no isi calculated
		      count[spike_count_detection_window-1]++;
		    }
	          if(spike_count_detection_window==2)
		    { // we have a first isi but no second isi
		      
		      fisi[spike_count_detection_window-1]=fisi[spike_count_detection_window-1]+f;
		      count[spike_count_detection_window-1]++;
		    }
	          if(spike_count_detection_window>=3 && spike_count_detection_window<max_num_spikes)
		    { // we have a first isi but no second isi
		      fisi[spike_count_detection_window-1]=fisi[spike_count_detection_window-1]+f;
		      sisi[spike_count_detection_window-1]=sisi[spike_count_detection_window-1]+s;
		      count[spike_count_detection_window-1]++;
		    }
		}
	    }
	}

      // now get the mean
      for(int i = 0; i < max_num_spikes-1;i++)
	{
	  if(i==0)
	    {
	      fisi[i]=-1.0;
	      sisi[i]=-1.0;
	    }
	  if(i==1)
	    {
	      if(count[i]==0)
		{
		  fisi[i]=-1.0;
		  sisi[i]=-1.0;
		}
	      else
		{
		  fisi[i]=(fisi[i]/count[i])/sampling_rate*1000;
		  sisi[i]=-1.0;
		}
	    }
	  if(i>1)
	    {
	      if(count[i]==0)
	  	{
	  	  fisi[i]=-1.0;
	  	  sisi[i]=-1.0;
	  	}
	      else
	  	{
	  	  fisi[i]=fisi[i]/count[i]/sampling_rate*1000;
	  	  sisi[i]=sisi[i]/count[i]/sampling_rate*1000;
	  	}
	    }
	}
    }
  return spike_count;
}

int adaptative_interspike_interval_distance_to_spike(int clu_no, int* clu, int* res, int res_lines, double* fisi, double* sisi, int* count, int number_detection_spikes, int number_distance_bins, double* distance_min_res, double* distance_max_res, int detection_window_res,  int * start_interval_index, int * end_interval_index, int interval_lines, int sampling_rate)
{
  // get the first and second inter spike intervals for detection windows that contains number_detection_spikes
  // bin the results according to the distance from the spikes of the detection windows to the previous spike

  /*

 -|-----------  distance to previous spike
             | reference spike
             ++++++++++++++++++++++ detection window with number_detection_spikes
                  |       |        
   */ 
  
  
  set_array_to_value (fisi, number_distance_bins,0);
  set_array_to_value (sisi, number_distance_bins,0);
  set_array_to_value (count, number_distance_bins,0);

  int k,spike_count,spike_count_detection_window;
  int f = 0;
  int s= 0;
  int second_spike_time=0 ; // first and second isi for a given reference spike
  spike_count=0;
  bool found_previous_spike;
  int distance;
  /// for every interval
  for(int inter = 0; inter < interval_lines; inter++) 
    {
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes within interval
  	{
  	  // if cell of interest fires, no guaranty that we can go back very far in time
  	  if (clu[j] == clu_no)
  	    {
  	      spike_count++;
  	  
	      // check if there are number_detection_spikes in the detection window
	      spike_count_detection_window =1; 
	      for (k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + detection_window_res); k++)
		{
		  if (clu[k] == clu_no)
		    {
		      spike_count_detection_window++;
		      if(spike_count_detection_window==2)
			{
			  second_spike_time=res[k];
			  f=res[k]-res[j];
			}
		      if(spike_count_detection_window==3)
			{
			  s=res[k]-second_spike_time;
			}
		    }
		}
	      if(spike_count_detection_window==number_detection_spikes)
		{
		  //cerr << "ref with 3 spikes : " << res[j] << '\n';
		  // check when was the previous spike from this cell
		  found_previous_spike=false;
		  k=j-1;
		  while (k >= start_interval_index[inter]&& k >=0)
		    {
		      if(clu[k]==clu_no)
			{
			  distance=res[j]-res[k];
			  // cerr << "previous : " << res[k] << " distance:" << distance << '\n';
			  found_previous_spike=true;
			  k=0; // end the while look
			}
		      k--;
		    }
		}
		 
	      if(spike_count_detection_window==number_detection_spikes&&found_previous_spike==true)
		{ // add the fisi and sisi to the right bin
		  
		  for(int k = 0; k < number_distance_bins; k++)
		    {
		      if(distance>=distance_min_res[k]&& distance<distance_max_res[k])
			{
			  //cerr << "bin " << k << " " << distance_min_res[k] << " " << distance_max_res[k] << '\n';
			  fisi[k]=fisi[k]+f;
			  sisi[k]=sisi[k]+s;
			  count[k]++;
			}
		    }
		}
  	    }
  	}
    }
  // now get the mean
  for(int i = 0; i < number_distance_bins;i++)
    {
      if(count[i]>0)
	{
	  fisi[i]=(fisi[i]/count[i])/sampling_rate*1000;
	  sisi[i]=(sisi[i]/count[i])/sampling_rate*1000;
	}

    }
  return spike_count;
}

void identify_burst_spikes(int* clu,int* res, int* burst,int res_lines,int max_burst_res)
{
  int j;
  bool found;
  
  // indentify single spikes that are part of burst
  for(int i = 0; i < res_lines;i++) // loop for each spike
    {
      found=false;
      // look back for a spike of the same cell
      j=i-1;
      while(j>=0&&res[i]-res[j]<max_burst_res&&found==false)
	{
	  if(clu[j]==clu[i]) // same cell fired within the burst
	    found=true;
	  j--;
	}

      // look forward for a spike of the same cell
      j=i+1;
      while(j<res_lines&&res[j]-res[i]<max_burst_res&&found==false)
	{
	  if(clu[j]==clu[i]) // same cell fired within the burst
	    found=true;
	  j++;

	}
      if(found==true)
	burst[i]=1;
    }
}


void identify_spike_bursts(int* cells, int cell_lines, int* clu,int* res,int res_lines,int max_burst_res,int* burst_res, int* burst_clu, int & burst_lines)
{ // identify individual bursts, not single spikes
  int latest_res;
  int lowest_res;
  int highest_res;
  int highest_index;
  int j;
  spike* burst = new spike[res_lines]; // array to store bursts
  bool found;
  burst_lines=0;
 
  //cerr << "identify bursts\n";
  for(int c = 0; c < cell_lines;c++) // loop for each cell
    {
      //cerr << "cell id: " << cells[c] << '\n';
      for(int i = 0; i < res_lines;i++)
	{
	  //cerr << "res i " << i <<'\n';
	  if(clu[i]==cells[c]) // we found a spike of this cell, check if it is a burst.
	    {
	      found=false;
	      // look back for a spike of the same cell
	      j=i-1;
	      latest_res=res[i];
	      while(j>=0&&latest_res-res[j]<max_burst_res)
		{
		  if(clu[j]==cells[c]) // same cell fired within the burst
		    {
		      found=true;
		      latest_res=res[j];
		    }
		  j--;
		}
	      lowest_res=latest_res;
	      
	      // look forward for a spike of the same cell
	      j=i+1;
	      latest_res=res[i];
	      highest_index=i;
	      while(j<res_lines&&res[j]-latest_res<max_burst_res)
		{
		  if(clu[j]==cells[c]) // same cell fired within the burst
		    {
		      found=true;
		      latest_res=res[j];
		      highest_index=j;
		    }
		  j++;
		}
	      highest_res=latest_res;
	     
	      if(found==true) // we have a burst
		{
		  //	  cerr << "burst found from " << lowest_res << " to " << highest_res << '\n';
		  burst[burst_lines].res=lowest_res+((highest_res-lowest_res)/2);
		  burst[burst_lines].clu=cells[c];
		  burst_lines++;
		  i=highest_index;
		}
	    }
	}
    }

  // sort the bursts accroding to the res values
  qsort(burst, burst_lines, sizeof(burst[0]), cmp_spike_res);

  // store burst data into 2 arrays
  for(int i = 0; i < burst_lines;i++)
    {
      burst_res[i]=burst[i].res;
      burst_clu[i]=burst[i].clu;
      //cerr << "burst " << i << " " << burst_res[i] << " " << burst_clu[i] << '\n';
    }




  delete[] burst;
}


void identify_isolated_spikes(int* clu,int* res, int* burst,int res_lines,int min_isolated_spike_res)
{
  int j;
  bool found;
  for(int i = 0; i < res_lines;i++) // loop for each spike
    {
      found=false;
      // look back for a spike of the same cell
      j=i-1;
      while(j>=0&&res[i]-res[j]<min_isolated_spike_res&&found==false)
	{
	  if(clu[j]==clu[i]) // same cell fired within the burst
	    found=true;
	  j--;
	}

      // look forward for a spike of the same cell
      j=i+1;
      while(j<res_lines&&res[j]-res[i]<min_isolated_spike_res&&found==false)
	{
	  if(clu[j]==clu[i]) // same cell fired within the burst
	    found=true;
	  j++;
	}
      
      if(found==false)
	burst[i]=2;
    }
}


void probability_autocorrelation(int clu_no, // cell of interest
				 int* clu,  
				 int* res, 
				 int res_lines,
				 double* histo, // pointer to one histogram
				 int histo_size, // histo_size
				 int window_size, // size of the window_size in res value
				 int* start_interval_index,
				 int* end_interval_index,
				 int interval_lines)
{
  /* calculate the probability autocorrelation within intervals */
  int count=0;
  count=autocorrelation(clu_no, // cell of interest
			clu,  
			res, 
			res_lines,
			histo, // pointer to one histogram
			histo_size, // histo_size
			window_size, // size of the window_size in res value
			start_interval_index,
			end_interval_index,
			interval_lines);
  for (int i = 0; i < histo_size; i++)
    {
      if (histo[i]!=0)
	{
	  histo[i]=histo[i]/count;
	}
      else
	{
	  histo[i]=0;
	}
    }
}

void probability_autocorrelation(int clu_no, int* clu, int* res, int res_lines, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines,bool only_first_spike)
{
  /* calculate the probability autocorrelation within intervals */
  int count=0;
  count=autocorrelation(clu_no, // cell of interest
			clu,  
			res, 
			res_lines,
			histo, // pointer to one histogram
			histo_size, // histo_size
			window_size, // size of the window_size in res value
			start_interval_index,
			end_interval_index,
			interval_lines,
			only_first_spike);
  for (int i = 0; i < histo_size; i++)
    {
      if (histo[i]!=0)
	{
	  histo[i]=histo[i]/count;
	}
      else
	{
	  histo[i]=0;
	}
    }
}


void cumulative_autocorrelation(double* one_histo, int size)
{/* calculate the cumulative spike-time autocorrelation
    the it starts at the middle point of the array and goes
    forward and backward summing up the values
 */

  if (size%2)
    {
      cerr << "function cumulative_autocorrelation, size is not an even number\n";
      return;
    }
  double s=0; // sum
  for(int i = size/2; i< size; i++)
    {
      s=s+one_histo[i];
      one_histo[i]=s;
    }
  s=0;
  for(int i=(size/2)-1;i>=0;i--)
    {
      s=s+one_histo[i];
      one_histo[i]=s;
    }
}
int probability_spikes_per_event(string prog_name,
				 int* cells,
				 int cell_lines,
				 int* clu,  
				 int* res,
				 int res_lines,
				 int* start_event_index,
				 int*  end_event_index,
				 int events_lines,
				 double* histo, 
				 int max_spikes_per_event, 
				 int* start_interval_index,
				 int* end_interval_index,
				 int interval_lines)
{
  /* make probability histograms for a list of cells, probability to get events with a given number of spikes*/
  double* one_histo;
  int* res_mod; // modified
  int count;
  res_mod = new int[res_lines];
  // copy res into res_mod
  for (int i = 0; i < res_lines; i++)
    {
      res_mod[i]=res[i];
    }

  // set the res value outside the interval_index to -1 
  // done so we dont care about these spikes outside intervals
  if (set_res_outside_interval_to_minus_one(interval_lines, start_interval_index,end_interval_index,res_lines, res_mod)==false)
    {
      cerr << prog_name << "problem with set_res_outside_interval_to_minus_one() in  probability_spikes_per_event\n";
      return 1; 	
    }
  // set histo to 0
  for (int i = 0; i < cell_lines; i++)
    {
      one_histo=histo+(max_spikes_per_event+1)*i;
      for (int j = 0 ; j < max_spikes_per_event+1; j++)
	{
	  one_histo[j]=0;
	}
    }
  
  /// for every events
  for(int inter = 0; inter < events_lines; inter++) 
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  count=0;
	  one_histo=histo+(max_spikes_per_event+1)*i;
	  for (int j = start_event_index[inter]; j <= end_event_index[inter]; j++) // for every spikes within events
	    {
	      // if cell of interest fires, and the res value is within intervals of interest (not -1)
	      if (clu[j] == cells[i]&& res_mod[j]!=-1)
		{
		  count++;
		}
	    }
	  // add the histogram
	  if(count<=max_spikes_per_event)
	    {
	      one_histo[count]++;
	    }
	}
    }

  // divide the histogram by the total number of events
  if(events_lines>0)
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  one_histo=histo+(max_spikes_per_event+1)*i;
	  for (int j = 0 ; j < max_spikes_per_event+1; j++)
	    {
	      one_histo[j]=one_histo[j]/events_lines;
	    }
	}
    }
  delete[] res_mod;
  return 0;
}



int cross_correlation_events(string prog_name,
			     int* cells,
			     int cell_lines,
			     int* clu,  
			     int* res, 
			     int res_lines,
			     int* events,
			     int events_lines,
			     double* histo, // pointer to all histograms
			     int histo_size, // one histo size
			     int window_size, // size of the window_size in res value
			     int* start_interval_index, 
			     int* end_interval_index, 
			     int interval_lines) 
{
  /* make crosscorrelation histograms for a list of cells, spikes around list of events */
  int* start_events_index;
  int* end_events_index;
  int* start_events;
  int* end_events;
  double* one_histo;
  int* res_mod; // modified
  int time_diff;
  int index;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (max-min)/(double)histo_size; // bin_size
  // get the res_index for beginning and end of the events windows
  start_events = new int[events_lines];
  end_events = new int[events_lines];
  start_events_index = new int[events_lines];
  end_events_index = new int[events_lines];
  res_mod = new int[res_lines];
  // copy res into res_mod
  for (int i = 0; i < res_lines; i++)
    {
      res_mod[i]=res[i];
    }

  // set the res value outside the interval_index to -1 
  // done so we dont care about these spikes outside intervals
  if (set_res_outside_interval_to_minus_one(interval_lines, start_interval_index,end_interval_index,res_lines, res_mod)==false)
    {
      cerr << prog_name << "problem with set_res_outside_interval_to_minus_one() in cross_correlation_events\n";
      return 1; 	
    }
  // calculate the beginning and end of event windows
  for (int i = 0; i < events_lines; i++)
    {
      start_events[i]=events[i]-window_size/2;
      end_events[i]=events[i]+window_size/2;
    }

  // get the index for the event windows
  if (res_index_for_intervals(prog_name, 
			      events_lines,
			      start_events,
			      end_events, 
			      res_lines, 
			      res,
			      start_events_index,
			      end_events_index)==false)
    {return 1;}

  // set histo to 0
  for (int i = 0; i < cell_lines; i++)
    {
      one_histo=histo+(histo_size*i);
      for (int j = 0 ; j < histo_size; j++)
	{
	  one_histo[j]=0;
	}
    }
  /// for every events
  for(int inter = 0; inter < events_lines; inter++) 
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  one_histo=histo+(histo_size*i);
	  for (int j = start_events_index[inter]; j <= end_events_index[inter]; j++) // for every spikes within events
	    {
	      // if cell of interest fires, and the res value is within intervals of interest (not -1)
	      if (clu[j] == cells[i]&& res_mod[j]!=-1)
		{
		  time_diff = res[j] - events[inter];
		  index = (int)(time_diff/interval+histo_size/2);
		  //		  cout << cells[i] << " " << res_mod[j] << " " <<start_events[inter] << " "   << events[inter] << " " << end_events[inter] << " " << time_diff << " " << index << "\n";
		  assert (index >= 0 && index < histo_size);
		  one_histo[index]++;
		}
	    }
	}
    }
  delete[] start_events_index;
  delete[] end_events_index;
  delete[] start_events;
  delete[] end_events;
  delete[] res_mod;
  return 0;
}
int cross_correlation_events_first_spike(string prog_name,
					 int* cells,
					 int cell_lines,
					 int* clu,  
					 int* res, 
					 int res_lines,
					 int* events,
					 int events_lines,
					 double* histo, // pointer to all histograms
					 int histo_size, // one histo size
					 int window_size, // size of the window_size in res value
					 int* start_interval_index, 
					 int* end_interval_index, 
					 int interval_lines) 
{
  /* make crosscorrelation histograms for a list of cells, 
     only use the first spike in each event
     
     in this function, the spikes in the first half of the events are not
     considered

*/

  int* start_events_index;
  int* end_events_index;
  int* start_events;
  int* end_events;
  double* one_histo;
  int* res_mod; // modified
  int time_diff;
  int index;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (max-min)/(double)histo_size; // bin_size
  // get the res_index for beginning and end of the events windows
  start_events = new int[events_lines];
  end_events = new int[events_lines];
  start_events_index = new int[events_lines];
  end_events_index = new int[events_lines];
  res_mod = new int[res_lines];
  // copy res into res_mod
  for (int i = 0; i < res_lines; i++)
    {
      res_mod[i]=res[i];
    }

  // set the res value outside the interval_index to -1 
  // done so we dont care about these spikes outside intervals
  if (set_res_outside_interval_to_minus_one(interval_lines, start_interval_index,end_interval_index,res_lines, res_mod)==false)
    {
      cerr << prog_name << "problem with set_res_outside_interval_to_minus_one() in cross_correlation_events\n";
      return 1; 	
    }
  // calculate the beginning and end of event windows
  for (int i = 0; i < events_lines; i++)
    {
      start_events[i]=events[i]; // changed so to consider only spike after the mid of interval
      end_events[i]=events[i]+window_size/2;
    }

  // get the index for the event windows
  if (res_index_for_intervals(prog_name, 
			      events_lines,
			      start_events,
			      end_events, 
			      res_lines, 
			      res,
			      start_events_index,
			      end_events_index)==false)
    {return 1;}

  // set histo to 0
  for (int i = 0; i < cell_lines; i++)
    {
      one_histo=histo+(histo_size*i);
      for (int j = 0 ; j < histo_size; j++)
	{
	  one_histo[j]=0;
	}
    }
  /// for each event
  for(int inter = 0; inter < events_lines; inter++) 
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  one_histo=histo+(histo_size*i);
	  for (int j = start_events_index[inter]; j <= end_events_index[inter]; j++) // for every spikes within events
	    {
	      // if cell of interest fires, and the res value is within intervals of interest (not -1)
	      if (clu[j] == cells[i]&& res_mod[j]!=-1)
		{
		  time_diff = res[j] - events[inter];
		  index = (int)(time_diff/interval+histo_size/2);
		  assert (index >= 0 && index < histo_size);
		  one_histo[index]++;
		  j=end_events_index[inter]; // end the loop at first spike
		}
	    }
	}
    }
  delete[] start_events_index;
  delete[] end_events_index;
  delete[] start_events;
  delete[] end_events;
  delete[] res_mod;
  return 0;
}
int cross_correlation_events_firing_rate(string prog_name,
					 int* cells,
					 int cell_lines,
					 int* clu,  
					 int* res, 
					 int res_lines,
					 int* events,
					 int events_lines,
					 double* histo, // pointer to all histograms
					 int histo_size, // one histo size
					 int window_size, // size of the window_size in res value
					 int sampling_rate, 
					 int* start_interval_index, 
					 int* end_interval_index, 
					 int* start_interval,
					 int* end_interval,
					 int interval_lines) 
{
  /* make crosscorrelation around events for a list of cells, print the firing rate */
  double* one_histo;
  if(cross_correlation_events(prog_name,
			      cells,
			      cell_lines,
			      clu,  
			      res,
			      res_lines,
			      events,
			      events_lines,
			      histo, // pointer to the histograms
			      histo_size, // histo_size(one_histo size)
			      window_size,// size of the window in res value
			      start_interval_index,
			      end_interval_index,
			      interval_lines)!=0) 
    {return 1;}
  // now get the valid time in ms in each bin of the histogram
  int start_events;
  int res_start_bin;
  int res_end_bin;
  double interval_res=(double)window_size/histo_size;
  double interval_ms=(double)interval_res/(double)sampling_rate*1000;
  double* kernel = new double[histo_size];
  set_array_to_value(kernel,histo_size,0);
  double proportion_in;
 
  // for each event
  for (int i = 0; i < events_lines; i++)
    {
      start_events=events[i]-window_size/2;
      // for each bin of the histo
      for (int j = 0; j < histo_size; j++)
	{
	  res_start_bin=start_events+(interval_res*j);
	  res_end_bin=res_start_bin+interval_res;

	  // loop for all intervals and check if you get portion of the bin in there
	  for (int k = 0; k < interval_lines; k++)
	    {
	      // go directly to the relevent intervals
	      while (res_end_bin>end_interval[k]&&k<interval_lines)
		{
		  k++;
		}
	      // find the proportion of the bin that was in the valid interval and add the time
	      /// bin:          ****
	      /// interval:       **********
	      if (res_start_bin<start_interval[k]&&
		  res_end_bin>=start_interval[k]&&
		  res_end_bin<=end_interval[k])
		{
		  proportion_in=(res_end_bin-start_interval[k])/(res_end_bin-res_start_bin); //overlap/bin size
		  kernel[j]=kernel[j]+proportion_in*interval_ms;
		}
	      /// bin:              ****
	      /// interval:       **********
	      if (res_start_bin>=start_interval[k]&&res_end_bin<=end_interval[k])
		{
		  kernel[j]=kernel[j]+interval_ms; // bin entirely in the cycle, add 1
		}
	      /// bin:                   ****
	      /// interval:       **********
	      if (res_start_bin>=start_interval[k]&&
		  res_start_bin<=end_interval[k]&&
		  res_end_bin>end_interval[k])
		{
		  proportion_in=(end_interval[k]-res_start_bin)/(res_end_bin-res_start_bin); //overlap/bin size
		  kernel[j]=kernel[j]+proportion_in*interval_ms;
		}
	      /// bin:      *******************
	      /// interval:    *****
	      if (res_start_bin<start_interval[k]&&
		  res_end_bin>end_interval[k])
		{
		  proportion_in=(end_interval[k]-start_interval[k])/(res_end_bin-res_start_bin);// interval/bin size
		  kernel[j]=kernel[j]+proportion_in*interval_ms;
		}
	    }
	}  
    }
  
  // then calculate the firing rate: count/time_sec
  for (int i = 0; i < cell_lines; i++)
    {
      one_histo=histo+(histo_size*i);
      for (int j = 0 ; j < histo_size; j++)
	{
	  one_histo[j]=one_histo[j]/(kernel[j]/1000);
	}
    }
  delete[] kernel;
  return 0;
}
double get_dirty_ratio_autocorrelation(int num_bins_histo,
				       int *data,
				       double ms_per_bin)
{
  /* return the ratio of number of spikes in refractory period
     versus number of spikes outside the refractory period
     
     can cope with asymetrical autocorrelation
  */
  int min_ms_in_auto = 20;
  double min_ms_per_bin = 0.5;
  if (ms_per_bin*num_bins_histo < min_ms_in_auto)
    {
      cerr << "function get_dirty_ratio_autocorrelation\n"
	   << "the autocorrelation needs to be at least " 
	   << min_ms_in_auto << " ms\n";
      return -1;
    }
  if (ms_per_bin < min_ms_per_bin)
    {
      cerr << "function get_dirty_ratio_autocorrelation\n"
	   << "the ms_per_bin needs to be "
	   << min_ms_per_bin << "ms or less\n";
      return -1;
    }

  double ms_to_skip_for_ref=.5; // because can only detect one spike at a time
                                // and the middle will always be empty even for noise
  double ms_to_skip_for_non_ref=4; // to make sure we are out of ref period
                                   
  double ms_refractory = 1.5;  
  double ms_non_refractory = 6; 
  int bin_to_skip_for_ref=(int)(ms_to_skip_for_ref/ms_per_bin);
  int bin_to_skip_for_non_ref=(int)(ms_to_skip_for_non_ref/ms_per_bin);
  int num_bins_refractory=(int)(ms_refractory/ms_per_bin);
  int num_bins_non_refractory=(int)(ms_non_refractory/ms_per_bin);

  int min_refractory_histo_index1=(num_bins_histo/2) - 
                                  bin_to_skip_for_ref - 
                                  num_bins_refractory ;
  int min_refractory_histo_index2=(num_bins_histo/2) + bin_to_skip_for_ref;

   int min_non_refractory_histo_index1=(num_bins_histo/2) -
                                       bin_to_skip_for_non_ref -
                                       num_bins_non_refractory;   
  int min_non_refractory_histo_index2=(num_bins_histo/2) + bin_to_skip_for_non_ref;   
  
  int num_spikes_refractory=0;
  int num_spikes_non_refractory=0;
  double ratio_numerator;
  double ratio_denominator;


  // left side of histo
  for(int j = 0 ; j < num_bins_non_refractory; j++)
    {
      num_spikes_non_refractory= 
	num_spikes_non_refractory+data[j+min_non_refractory_histo_index1];
    }
  // right side of histo
  for(int j = 0 ; j < num_bins_non_refractory; j++)
    {
      num_spikes_non_refractory= 
	num_spikes_non_refractory+data[j+min_non_refractory_histo_index2];
    }
  // left side of histo
  for(int j = 0; j < num_bins_refractory; j++)
    {
      
      num_spikes_refractory= 
	num_spikes_refractory + data[j+min_refractory_histo_index1 ]; 
    }
  // right side of histo
  for(int j = 0; j < num_bins_refractory; j++)
    {
      num_spikes_refractory= 
	num_spikes_refractory + data[j+min_refractory_histo_index2 ];
    }
  
  ratio_numerator=((double)num_spikes_refractory/num_bins_refractory);
  ratio_denominator= ((double)num_spikes_non_refractory/num_bins_non_refractory);
  
  if (ratio_denominator == 0) // no spikes outside the refractory, this measure is nonsense
    {
      return -1; 
    }
  else
    {
      return (ratio_numerator/ratio_denominator);
    }
}
void crosscorrelation(int clu_no1, // cell of interest1
		      int clu_no2, // cell of interest2
		      int* clu,  
		      int* res, 
		      int res_lines,
		      double* histo, // pointer to one histogram
		      int histo_size, // histo_size
		      int window_size) // size of the window_size in res value
  
{
  /* make crosscorrelation between a pair of cells */
  int time_diff;
  int index,k;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (double)(max - min)/histo_size; // bin_size
  for (int i = 0; i < histo_size; i++)
    {
      histo[i] = 0;
    }
  for (int j = 0; j < res_lines; j++) // for every spikes
    {
      // if cell 1 fires
      if (clu[j] == clu_no1)
	{
	  
	  // check if there is a spike from cell2 in the window
	  // check backwark, within the interval and within the time window
	  
	  for (k = j-1; (res[k] > res[j] - window_size/2) && (k>-0); k--)
	    {
	      if (clu[k] == clu_no2)
		{
		  time_diff = res[k] - res[j];
		  index = (int)(time_diff/interval + histo_size/2);
		  assert (index >= 0 && index < histo_size);
		  histo[index]++;
		}
	    }
	  
	      // check forward within the interval and within the time window
	  for (k = j+1;(res[k] < res[j] + window_size/2)&&(k<res_lines); k++)
		{
		  if (clu[k] == clu_no2)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		  
		}
	}
    }
}
void crosscorrelation(int clu_no1, // cell of interest1
		      int clu_no2, // cell of interest2
		      int* clu,  
		      int* res, 
		      int res_lines,
		      int* histo, // pointer to one histogram
		      int histo_size, // histo_size
		      int window_size) // size of the window_size in res value
  
{
  /* make crosscorrelation between a pair of cells */
  int time_diff;
  int index,k;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (double)(max - min)/histo_size; // bin_size
  for (int i = 0; i < histo_size; i++)
    {
      histo[i] = 0;
    }
  for (int j = 0; j < res_lines; j++) // for every spikes
    {
      // if cell 1 fires
      if (clu[j] == clu_no1)
	{
	  
	  // check if there is a spike from cell2 in the window
	  // check backwark, within the interval and within the time window
	  
	  for (k = j-1; (res[k] > res[j] - window_size/2) && (k>-0); k--)
	    {
	      if (clu[k] == clu_no2)
		{
		  time_diff = res[k] - res[j];
		  index = (int)(time_diff/interval + histo_size/2);
		  assert (index >= 0 && index < histo_size);
		  histo[index]++;
		}
	    }
	  
	      // check forward within the interval and within the time window
	  for (k = j+1;(res[k] < res[j] + window_size/2)&&(k<res_lines); k++)
		{
		  if (clu[k] == clu_no2)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		  
		}
	}
    }
}
void crosscorrelation(int clu_no1, // cell of interest1
		      int clu_no2, // cell of interest2
		      int* clu,  
		      int* res, 
		      int res_lines,
		      double* histo, // pointer to one histogram
		      int histo_size, // histo_size
		      int window_size, // size of the window_size in res value
		      int* start_interval_index,
		      int* end_interval_index,
		      int interval_lines)
{
  /* make a crosscorrelation for a pair of cells, within intervals only */
  int time_diff;
  int index,k;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (double)(max - min)/histo_size; // bin_size
  for (int i = 0; i < histo_size; i++)
    {
      histo[i] = 0;
    }
  for(int inter = 0; inter < interval_lines; inter++)  // for every interval
    { 
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes
	{
	  // if cell 1 fires
	  if (clu[j] == clu_no1)
	    {
	      // check if there is a spike from cell2 in the window
	      // check backwark, within the interval and within the time window
	      for (k = j-1; (k >= start_interval_index[inter]) && (res[k] > res[j] - window_size/2); k--)
		{
		  if (clu[k] == clu_no2)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		}
	      // check forward within the interval and within the time window
	      for (k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + window_size/2); k++)
		{
		  if (clu[k] == clu_no2)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		  
		}
	    }
	}
    }
}
void probability_crosscorrelation(int clu_no1, // cell of interest1
				  int clu_no2, // cell of interest2
				  int* clu,  
				  int* res, 
				  int res_lines,
				  double* histo, // pointer to one histogram
				  int histo_size, // histo_size
				  int window_size, // size of the window_size in res value
				  int* start_interval_index,
				  int* end_interval_index,
				  int interval_lines)
{
  /* calculate the probability of crosscorrelation events between pair of cells within intervals */
  int count = 0;
  int time_diff;
  int index,k;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (double)(max - min)/histo_size; // bin_size
  for (int i = 0; i < histo_size; i++)
    {
      histo[i] = 0;
    }
  for(int inter = 0; inter < interval_lines; inter++)  // for every interval
    { 
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes
	{
	  // if cell 1 fires
	  if (clu[j] == clu_no1)
	    {
	      count++;
	      // check if there is a spike from cell2 in the window
	      // check backwark, within the interval and within the time window
	      for (k = j-1; (k >= start_interval_index[inter]) && (res[k] > res[j] - window_size/2); k--)
		{
		  if (clu[k] == clu_no2)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		}
	      
	      // check forward within the interval and within the time window
	      for (k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + window_size/2); k++)
		{
		  if (clu[k] == clu_no2)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		  
		}
	    }
	}
    }
  if(count>0)
    {
      for (int i = 0; i < histo_size; i++)
	{
	  histo[i] = histo[i]/count;
	}
    }
  else
    {
      for (int i = 0; i < histo_size; i++)
	{
	  histo[i] = 0;
	}
    }
 }

void probability_crosscorrelation_rank(int clu_no1, 
				       int clu_no2, 
				       int* clu,
				       int* res, 
				       int res_lines,
				       int rank, 
				       int* rank_array, 
				       double* histo,
				       int histo_size, 
				       int window_size, 
				       int* start_interval_index, 
				       int* end_interval_index, 
				       int interval_lines)
{
  /* calculate the probability of crosscorrelation events between pair of cells within intervals
     only consider the spike of cell one that have the right rank within a burst
     code copied from probability_crosscorelation()
  */
 int count = 0;
  int time_diff;
  int index,k;
  int min = 0 - window_size/2;
  int max = 0 + window_size/2;
  double interval = (double)(max - min)/histo_size; // bin_size
  for (int i = 0; i < histo_size; i++)
    {
      histo[i] = 0;
    }
  for(int inter = 0; inter < interval_lines; inter++)  // for every interval
    { 
      assert(end_interval_index[inter] <= res_lines);
      for (int j = start_interval_index[inter]; j < end_interval_index[inter]; j++) // for every spikes
	{
	  // if cell 1 fires and spike has the right rank
	  if (clu[j] == clu_no1 && rank_array[j]==rank)
	    {
	      count++;
	      // check if there is a spike from cell2 in the window
	      // check backwark, within the interval and within the time window
	      for (k = j-1; (k >= start_interval_index[inter]) && (res[k] > res[j] - window_size/2); k--)
		{
		  if (clu[k] == clu_no2)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		}
	      
	      // check forward within the interval and within the time window
	      for (k = j+1; k < end_interval_index[inter] && (res[k] < res[j] + window_size/2); k++)
		{
		  if (clu[k] == clu_no2)
		    {
		      time_diff = res[k] - res[j];
		      index = (int)(time_diff/interval + histo_size/2);
		      assert (index >= 0 && index < histo_size);
		      histo[index]++;
		    }
		  
		}
	    }
	}
    }
  if(count>0)
    {
      for (int i = 0; i < histo_size; i++)
	{
	  histo[i] = histo[i]/count;
	}
    }
  else
    {
      for (int i = 0; i < histo_size; i++)
	{
	  histo[i] = 0;
	}
    }
}


int get_num_spikes_in_histo(int num_bins,
			    int* data)
{
  /* get the number of spikes in a histogram */
  int tot= 0;
  for (int i = 0; i < num_bins; i++)
    {
      tot=tot+data[i];
    }
  return tot;
}

void spike_rank_in_burst(int* clu, int* res, int res_lines, int* rank, int burst_length_res_value)
{
  int j;
  for (int i = 0; i < res_lines;i++)
    {
      rank[i]=1;  // by default set as the first spike of the burst
      j=i-1;
      while(j>=0 && res[i]-res[j]<=burst_length_res_value)
	{
	  if(clu[i]==clu[j])
	    {
	      rank[i]++;
	    }
	  j--;
	}
    }
  return;
}
int jitter_first_spike_per_cell(string prog_name, int* cells,int cell_lines,int* clu, int* res,int res_lines,int* events,int events_lines,int event_duration_res,int* start_interval,int* end_interval, int interval_lines, double* jitter_first_spike, int* number_first_spikes, double* latency_first_spike,double* proportion_events_with_spike)
{
  // assumes that events are chronologically arranged
  // invalid res should be set to -1
  double* first_spike_time;
  int num_first_spikes;
  int num_valid_events=0;
  bool* is_within;
  int last_res_index;
  first_spike_time = new double[events_lines];
  is_within = new bool[events_lines];

  // check which events are within the interval
  for(int i = 0; i < events_lines;i++)
    {
      is_within[i]=false;
      for(int j=0; j < interval_lines; j++)
	{
	  if(events[i]>=start_interval[j]&&events[i]<=end_interval[j])
	    {
	      is_within[i]=true;
	      num_valid_events++;
	    }
	}
    }
  
  for(int i = 0; i < cell_lines; i++)
    {
      num_first_spikes=0;
      last_res_index=0;
      for(int j = 0; j < events_lines;j++)
	{
	  if(is_within[j]==true) // this event was within the interval
	    {
	      // check if there is a spike of the neuron in the event
	      for(int k = last_res_index; k < res_lines; k++)
		{
		  if(clu[k]==cells[i]&&res[k]>events[j]&&res[k]<events[j]+event_duration_res)
		    {
		      first_spike_time[num_first_spikes]=res[k]-events[j];
		      num_first_spikes++;
		      last_res_index=k;
		      k=res_lines;
		    }
		}
	    }
	}
      
      jitter_first_spike[i]=standard_deviation(num_first_spikes,first_spike_time,-1.0);
      latency_first_spike[i]=mean(num_first_spikes,first_spike_time,-1.0);
      number_first_spikes[i]=num_first_spikes;
      proportion_events_with_spike[i]=(double)num_first_spikes/(double)num_valid_events;
    }
  delete[] first_spike_time;
  delete[] is_within;
  return 0;
}
int jitter_first_spike_per_cell_random(string prog_name, int* cells,int cell_lines,int* clu, int* res,int res_lines,int* events,int events_lines,int event_duration_res,int* start_interval,int* end_interval, int interval_lines, double* jitter_first_spike, int* number_first_spikes, double* latency_first_spike,double* proportion_events_with_spike)
{
  // assumes that events are chronologically arranged
  // invalide res should be set to -1
  
  /*
    the spike time within the interval are reset to a 
    random value within the same event to get 
    values that would be obtain by chance if spikes 
    occurred at random time points within the events
   */

  double* first_spike_time;
  int num_first_spikes;
  int num_valid_events=0;
  bool* is_within;
  int last_res_index;
  int num_spikes_within_event;
  int rand_time;
  int min_rand_time;
  first_spike_time = new double[events_lines];
  is_within = new bool[events_lines];
  // check which events are within the interval
  for(int i = 0; i < events_lines;i++)
    {
      is_within[i]=false;
      for(int j=0; j < interval_lines; j++)
	{
	  if(events[i]>=start_interval[j]&&events[i]<=end_interval[j])
	    {
	      is_within[i]=true;
	      num_valid_events++;
	    }
	}
    }
  for(int i = 0; i < cell_lines; i++)
    {
      num_first_spikes=0;
      last_res_index=0;
      for(int j = 0; j < events_lines;j++)
	{
	  if(is_within[j]==true) // this event was within the interval
	    {
	      // check if there is a spike of the neuron in the event
	      num_spikes_within_event=0;
	      min_rand_time=event_duration_res;
	      for(int k = last_res_index; k < res_lines; k++)
		{
		  if(clu[k]==cells[i]&&res[k]>events[j]&&res[k]<events[j]+event_duration_res)
		    {
		      num_spikes_within_event++;
		      rand_time=rand()%(event_duration_res-1)+1; // equivalent range as real value, can't be 0 or event_duration_res 
		      if(rand_time<min_rand_time)
			{
			  min_rand_time=rand_time;
			}
		    }
		  if(res[k]>events[j]+event_duration_res)
		    {
		      last_res_index=k;
		      k=res_lines; // to end to for loop asap, assuming res value are ordered
		    }
		}
	      if(num_spikes_within_event>0)
		{
		  first_spike_time[num_first_spikes]=min_rand_time;
		  num_first_spikes++;
		}
	    }
	}
      jitter_first_spike[i]=standard_deviation(num_first_spikes,first_spike_time,-1.0);
      latency_first_spike[i]=mean(num_first_spikes,first_spike_time,-1.0);
      number_first_spikes[i]=num_first_spikes;
      proportion_events_with_spike[i]=(double)num_first_spikes/(double)num_valid_events;
    }
  
  delete[] first_spike_time;
  delete[] is_within;
  return 0;
}
