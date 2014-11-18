/**************************************************************************
These functions use the code from the Numerical Recipies
That should be changed sooner or later 

For ease of compiling programs, the objects from the NR code
should be only use in this section. The NR include files are only here. 
That should allow smooth transition from that code to a gnu library

kevin allen
01.02.2008
**************************************************************************/
#include <fftw3.h>
#include "nr3.h"
#include "moment.h"
#include "fourier.h"
#include "convlv.h"
#include "correl.h"
using namespace std;

/*****************************************************************
/// function to make a filter function for a band pass filter ////
/// a low and high pass filter function is made and then      ////
/// they are multiplied together to give the band pass filter ////
/// function                                                  ////
*****************************************************************/
bool make_butterworth_filter(int sampling_rate, // max freq is sr/2
			     int filter_length, //
			     double* filter_function, // size m
			     double low_pass, // lower cut-off frequency
			     double high_pass) // higher cut-off frequency
{
  int n_low; // order of filter
  int n_high; // order of filter
  double* function_low_pass; 
  double* function_high_pass;
  double frequency_steps=(double)sampling_rate/2/(double)filter_length;
  double frequency;
  int size_double=sizeof(double);
  if (low_pass < 0 || low_pass > sampling_rate/2)
    {
      cerr << "lower_pass should be between 0 and " << sampling_rate/2 << "\n";
      cerr <<  "make_butterworth_filter()\n" ;
      return false;
    }
  if (high_pass < low_pass || high_pass > sampling_rate/2)
    {
      cerr << "high_pass should be between " << low_pass << " and " << sampling_rate/2 << "\n";
      cerr << "is " << high_pass << '\n';
      cerr <<  "make_butterworth_filter()\n" ;
      return false;
    }
  // allocate memory
  function_low_pass = (double*)malloc(size_double*filter_length); // returns pointer to first element
  function_high_pass = (double*)malloc(size_double*filter_length);
  // set the order of the filters
  if (low_pass>=0&&low_pass<15)
    {
      n_low=15;
    }
  if (low_pass>=15 &&low_pass<85)
    {
      n_low=19;
    }
  if (low_pass>=85)
    {
      n_low=19;
    }
  if (high_pass>=0&&high_pass<15)
    {
      n_high=15;
    }
  if (high_pass>=15 &&high_pass<85)
    {
      n_high=19;
    }
  if (high_pass>=85)
    {
      n_high=19;
    }
  // make the function for low pass
  frequency=0;
  for (int i = 0; i < filter_length; i++)
    {      
      function_low_pass[i]= 1/sqrt(1+pow((frequency/high_pass),2*n_high));
      frequency=frequency+frequency_steps;
    }
  // make the function for high pass
  frequency=0;
  for (int i = 0; i < filter_length; i++)
    {
      function_high_pass[i]=1-(1/sqrt(1+pow((frequency/low_pass),2*n_low)));
      frequency=frequency+frequency_steps;
    }
  // make the product of the two function
  frequency=0;
  for (int i = 0; i < filter_length; i++)
    {
      filter_function[i]=function_high_pass[i]*function_low_pass[i];
    }
  free(function_low_pass);
  free(function_high_pass);
  return true;
}


/******************************************************************************
Takes one strech of data and do the fourier transform.
The values are the squares of the absolute values of the DFT amplitudes
code comes from
http://www.fftw.org/fftw2_doc/fftw_2.html
*****************************************************************************/
int power_spectrum_fftw(char* prog_name, double* input_data, int num_samples, int sampling_rate,double* output_frequency, double* output_power)
{
  // output_frequency and output_power should have size of num_samples/2+1
  int i;
  if (num_samples <=0)
    {
      fprintf(stderr,"%s: power_spectrum_fftw\n",prog_name);
      fprintf(stderr,"num_samples should be larger than 0\n");
      return -1;
    }
  if (sampling_rate <=0 || sampling_rate>=100000)
    {
      fprintf(stderr,"%s: power_spectrum_fftw\n",prog_name);
      fprintf(stderr,"sampling_rate should be between 0 and 100000 Hz\n You gave %d\n",sampling_rate);
      return -1;
    }
  // num_samples should be a power of 2
  if (!(((num_samples | (num_samples - 1)) + 1) / 2 == num_samples))
    {
      fprintf(stderr,"%s: power_spectrum_fftw\n",prog_name);
      fprintf(stderr,"num_samples should be a power of 2\nYou gave %d\n",num_samples);
      fprintf(stderr,"try one of the following values\n");
      for (i = 10; i < 18; i++)
	{
	  fprintf(stderr,"%d\n",(int)pow((double)2,(double)i));
	}	
      return -1; 
    }
  double frequency_steps=(double)(sampling_rate/2)/((double)num_samples/2+1); // Nyquist freq. 
  double normalization=1/(double)(num_samples*num_samples);
  double *in;
  double *out; 
  out= (double*) fftw_malloc(sizeof(double) * num_samples);
  in= (double*) fftw_malloc(sizeof(double) * num_samples);
  fftw_plan fftw_plan_forward; // plan to do the fft
  fftw_plan_forward= fftw_plan_r2r_1d(num_samples,in,out,FFTW_R2HC,FFTW_MEASURE);
  for (i = 0; i < num_samples; i++)
    in[i]=input_data[i];
  fftw_execute(fftw_plan_forward);
  // normalize
  output_power[0]=normalization*(out[0]*out[0]);  /* DC component */
  for (i = 1; i < (num_samples+1)/2; ++i)  /* (k < num_samples/2 rounded up) */
    output_power[i]=normalization*(out[i]*out[i] + out[num_samples-i]*out[num_samples-i]);
  if (num_samples % 2 == 0) /* num_samples is even */
    output_power[num_samples/2]=normalization*(out[num_samples/2]*out[num_samples/2]);  /* Nyquist freq. */
  for(i = 0; i < num_samples/2+1;i++)
    output_frequency[i]=frequency_steps*i;
  
  fftw_destroy_plan(fftw_plan_forward);
  fftw_free(out);  
  fftw_free(in);
  return(0);
}

int power_spectrum_fftw_average_k_segments(char* prog_name, double* input_data, int num_samples, int segment_size, int sampling_rate,double* frequency, double* power)
{
  // calculate a psd for each segment and average all psd to get a mean psd
   // output_frequency and output_power should have size of num_samples/2+1
  int i;
  if (num_samples <=0)
    {
      fprintf(stderr,"%s: power_spectrum_fftw\n",prog_name);
      fprintf(stderr,"num_samples should be larger than 0\n");
      return -1;
    }
  if (sampling_rate <=0 || sampling_rate>=100000)
    {
      fprintf(stderr,"%s: power_spectrum_fftw\n",prog_name);
      fprintf(stderr,"sampling_rate should be between 0 and 100000 Hz\n You gave %d\n",sampling_rate);
      return -1;
    }
  // num_samples should be a power of 2
  if (!(((segment_size | (segment_size - 1)) + 1) / 2 == segment_size))
    {
      fprintf(stderr,"%s: power_spectrum_fftw_average_k_segments\n",prog_name);
      fprintf(stderr,"segment_size should be a power of 2\nYou gave %d\n",segment_size);
      fprintf(stderr,"try one of the following values\n");
      for (i = 10; i < 18; i++)
	{
	  fprintf(stderr,"%d\n",(int)pow((double)2,(double)i));
	}	
      return -1; 
    }
  double frequency_steps=(double)(sampling_rate/2)/((double)segment_size/2+1); // Nyquist freq. 
  double normalization=1/(double)(segment_size*segment_size);
  int complete_segments = num_samples/segment_size;
  int size_last_segment = num_samples%segment_size;
  double *dptr;
  double *in;
  double *out; 

  out= (double*) fftw_malloc(sizeof(double) * segment_size);
  in= (double*) fftw_malloc(sizeof(double) * segment_size);
  fftw_plan fftw_plan_forward; // plan to do the fft
  fftw_plan_forward= fftw_plan_r2r_1d(segment_size,in,out,FFTW_R2HC,FFTW_MEASURE);

  for (int i = 0; i < segment_size/2+1;i++)
    power[i]=0;

  for (int i = 0; i < complete_segments; i++)
    {
      // ideally, we would do data windowing, see page 656 NR
      dptr=input_data+(i*segment_size);
      for(int j = 0; j < segment_size;j++)
	in[j]=dptr[j];
      
      // execute
      fftw_execute(fftw_plan_forward);

      // add normalized pds to power array
      power[0]+=normalization*(out[0]*out[0]);  /* DC component */
      for (int j = 1; j < (segment_size+1)/2; ++j)  /* (k < segment_size/2 rounded up) */
	power[j]+=normalization*(out[j]*out[j] + out[segment_size-j]*out[segment_size-j]);
      if (segment_size % 2 == 0) /* segment_size is even */
	power[segment_size/2]+=normalization*(out[segment_size/2]*out[segment_size/2]);  /* Nyquist freq. */
    }
  
  if(size_last_segment!=0)
    {
      dptr=input_data+(complete_segments*segment_size);
      for(int j = 0; j < size_last_segment;j++)
	in[j]=dptr[j];
      for(int j = size_last_segment; j < segment_size;j++)
	in[j]=0;
      // execute
      fftw_execute(fftw_plan_forward);
      
      // add normalized pds to power array
      power[0]+=normalization*(out[0]*out[0]);  /* DC component */
      for (i = 1; i < (segment_size+1)/2; ++i)  /* (k < segment_size/2 rounded up) */
	power[i]+=normalization*(out[i]*out[i] + out[segment_size-i]*out[segment_size-i]);
      if (segment_size % 2 == 0) /* segment_size is even */
	power[segment_size/2]+=normalization*(out[segment_size/2]*out[segment_size/2]);  /* Nyquist freq. */
    }

  
  // get the mean from the sum of psd
  if(size_last_segment!=0)
    for(int i = 0; i < segment_size/2+1;i++)
      {
	power[i]=power[i]/complete_segments+1;
      }
  else
    for(int i = 0; i < segment_size/2+1;i++)
      {
	power[i]=power[i]/complete_segments;
      }
  
  for(int i = 0; i < segment_size/2+1;i++)
    frequency[i]=frequency_steps*i;  
  
  fftw_destroy_plan(fftw_plan_forward);
  fftw_free(out);  
  fftw_free(in);
  return 0;
}












int power_spectrum_fftw_2d(char* prog_name, double* input_data, int input_size_x, int input_size_y,int sampling_rate, double* output_power)
{
  // output_frequency and output_power should have a size of input_size_x*(input_size_y/2+1)??
  int i;
  if (input_size_x <=0)
    {
      fprintf(stderr,"%s: power_spectrum_fftw_2d\n",prog_name);
      fprintf(stderr,"input_size_x should be larger than 0\n");
      return -1;
    }
  if (input_size_y <=0)
    {
      fprintf(stderr,"%s: power_spectrum_fftw_2d\n",prog_name);
      fprintf(stderr,"input_size_y should be larger than 0\n");
      return -1;
    }
  if (sampling_rate <=0 || sampling_rate>=100000)
    {
      fprintf(stderr,"%s: power_spectrum_fftw_2d\n",prog_name);
      fprintf(stderr,"sampling_rate should be between 0 and 100000 Hz\n You gave %d\n",sampling_rate);
      return -1;
    }
  
  // the input should be padded to the next power of two 
  // because many fft needs to be done and otherwise treated as period image
  if (!(((input_size_x | (input_size_x - 1)) + 1) / 2 == input_size_x))
    {
      fprintf(stderr,"%s: power_spectrum_fftw_2d\n",prog_name);
      fprintf(stderr,"input_size_x should be a power of 2\nYou gave %d\n",input_size_x);
      fprintf(stderr,"try one of the following values\n");
      for (i = 10; i < 18; i++)
	{
	  fprintf(stderr,"%d\n",(int)pow((double)2,(double)i));
	}	
      return -1; 
    }
  if (!(((input_size_y | (input_size_y - 1)) + 1) / 2 == input_size_y))
    {
      fprintf(stderr,"%s: power_spectrum_fftw_2d\n",prog_name);
      fprintf(stderr,"input_size_x should be a power of 2\nYou gave %d\n",input_size_y);
      fprintf(stderr,"try one of the following values\n");
      for (i = 10; i < 18; i++)
	{
	  fprintf(stderr,"%d\n",(int)pow((double)2,(double)i));
	}
      return -1; 
    }

  int total_size=input_size_x*input_size_y;
  double *in;
  double *out; 
  out= (double*) fftw_malloc(sizeof(double) * total_size);
  in= (double*)  fftw_malloc(sizeof(double) * total_size);
  fftw_plan fftw_plan_forward; // plan to do the fft
  fftw_plan_forward=fftw_plan_r2r_2d(input_size_x,input_size_y,in,out,
				     FFTW_R2HC,FFTW_R2HC,
				     FFTW_MEASURE);
  for (i = 0; i < total_size; i++)
    in[i]=input_data[i];
  fftw_execute(fftw_plan_forward);
  
  // need to reintroduce the normalization
  /*
  output_power[0]=(out[0]*out[0]);
  for (i = 1; i < input_size_x*(input_size_y+1/2); ++i) 
    output_power[i]=(out[i]*out[i] + out[total_size-i]*out[total_size-i]);
  if (total_size % 2 == 0)
    output_power[total_size/2]=(out[total_size/2]*out[total_size/2]); 
  */


  fftw_destroy_plan(fftw_plan_forward);
  fftw_free(out);  
  fftw_free(in);


 
  return(0);
}


/****************************************************************************
band_pass_filter_one_channel_fftw
Take the raw data from one channel, do the fft and then band pass filter 
uses the fftw code
*****************************************************************************/
int band_pass_filter_one_channel_fftw(char* prog_name, short* channel_data, int num_samples, int filtered_signal_size, int sampling_rate,double lower_pass, double higher_pass)
{
  /////////////////////////////////////////////////////////////////////////////////////////////////
  // Because FFTW3 works faster with n is a pow of 2              //
  // we need to do the entire channel in a few steps                //
  // use windows that overlap                                                   //
  // **********                                                   //
  //        **********                                            //
  //               ***********                                    //
  //                       ***********                            //
  //                                                              //
  // the overlap prevent the artefacts that occurs at the end of  //
  // the filtered segment                                         //
  //                                                              //
  // or if the segment is too short, then pad with 0              //
  //////////////////////////////////////////////////////////////////
  int i, j; // counters
  // checks for arguments
  if (num_samples <=0)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"num_samples should be larger than 0\n");
      return -1;
    }
  if (sampling_rate <=0 || sampling_rate>=100000)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"sampling_rate should be between 0 and 100000 Hz\n You gave %d\n",sampling_rate);
      return -1;
    }
  // should be a power of 2
  if (!(((filtered_signal_size | (filtered_signal_size - 1)) + 1) / 2 == filtered_signal_size))
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"filtered_signal_size should be a power of 2\nYou gave %d\n",filtered_signal_size);
      fprintf(stderr,"try one of the following values\n");
      for (i = 10; i < 18; i++)
	{
	  fprintf(stderr,"%d\n",(int)pow((double)2,(double)i));
	}	
      return -1; 
    }
  if(lower_pass <=0 || lower_pass>=sampling_rate/2)
    {
      // if lower_pass is set at 0, the filtered signal will be at 0
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"lower_pass needs to be between 0 and %d Hz\n You gave %lf\n",sampling_rate/2,lower_pass);
      return -1;
    }
  if(higher_pass > sampling_rate/2)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"higher_pass is larger than sampling_rate/2\n You gave %lf\n",higher_pass);
      return -1;
    }
  if(lower_pass >= higher_pass)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"lower_pass should be smaller than higher_pass\n You gave %lf as min and %lf as max\n",lower_pass,higher_pass);
      return -1;
    }
  // in fftw3, m has a different meaning than NR3
  // in fftw3 it is the size of the complex array returned by 
  // the fft
  int m = filtered_signal_size/2+1;
  int overlap; // size of overlap between two windows at one end
  if (filtered_signal_size < 10000)
    {
      overlap=filtered_signal_size/2; // to minimise artefacts
    }
  else
    {
      overlap=filtered_signal_size/3; 
    }
  int non_overlap=filtered_signal_size-overlap; // the beginning of window until overlap
  int window_end_chopped=overlap/2; //what will not be in the data in the end 
  int num_windows;
  double* filter_function; // kernel to do the filtering after the fft
  filter_function = (double*) malloc(sizeof(double)*m);
  fftw_complex *out; // complex array return by fft forward
  double* filtered_signal; // will go in and out of the fft
  fftw_plan fft_plan_forward; // plan to do fft forward,
  fftw_plan fft_plan_backward; 
  out= (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * filtered_signal_size);
  filtered_signal=(double*) fftw_malloc(sizeof(double) * filtered_signal_size);
  // create the plan to do the fft
  fft_plan_forward= fftw_plan_dft_r2c_1d(filtered_signal_size, filtered_signal, out,FFTW_MEASURE);
  fft_plan_backward= fftw_plan_dft_c2r_1d(filtered_signal_size, out, filtered_signal,FFTW_MEASURE);
  make_butterworth_filter(sampling_rate, // max freq is sr/2
			  m, // m
			  filter_function, // size m
			  lower_pass, // lower cut-off frequency
			  higher_pass); // higher cut-off frequency
  int start, end; // index for start and end of window
  if (num_samples>filtered_signal_size)// there is more than one window for the fft
    {
      // calculate the number of windows needed to fft channel //
      end=filtered_signal_size-window_end_chopped; // first window has that size
      num_windows=1;
      while (end < num_samples)
	{
	  end=end+non_overlap; // the subsequent windows are smaller because cut at both ends
	  num_windows++;
	}
      // loop and do fft and filtering for each window and then copy in 
      // channel data
      for (i = 0; i < num_windows; i++)
	{
	  if (i==0)
	    {
	      start=0;
	      end=filtered_signal_size-window_end_chopped;
	    }
	  if (i != num_windows-1&&i!=0)
	    {// not the last, not the first
	      start = (i * non_overlap)-window_end_chopped; // first window is window_end_chopped smaller than other
	      end = start + filtered_signal_size;
	    }
	  if (i== num_windows-1) // last block
	    {
	      // needs to be correct size but ends at the end of data
	      end = num_samples - 1;
	      start = end - filtered_signal_size;
	    }
	  // put the data into the vector
	  for (j = 0; j < filtered_signal_size; j++)
	    {
	      filtered_signal[j] =  channel_data[start+j];
	    }
	  // do the fft forward, will give us an array of complex values
	  fftw_execute(fft_plan_forward); // results is stored in out array
	  
	  // do the filtering, array out has a size of m
	  for(j=0; j < m;j++)
	    {
	      out[j][0]=out[j][0]*filter_function[j];
	      out[j][1]=out[j][1]*filter_function[j];
	    }
	  // reverse the fft
	  fftw_execute(fft_plan_backward);
	  // rescale the results by the factor of filtered_signal_size
	  for (j=0;j < filtered_signal_size;j++)
	    {
	      filtered_signal[j]=filtered_signal[j]/filtered_signal_size;
	    }
	  // copy the filtered data back to channel_data array
	  if (i==0 && i != num_windows-1) // first window but not last window
	    {
	      for (j = 0; j < filtered_signal_size-window_end_chopped; j++)
		{
		  // from beginning but not the end that will be in the next segment
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    }
	  if (i!=0 && i != num_windows-1) // middle window
	    {
	      for (j = window_end_chopped; j < filtered_signal_size - window_end_chopped; j++)
		{
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    }
	  if (i==num_windows-1) // last window
	    {
	      for (j = window_end_chopped; j <= filtered_signal_size; j++)
		{
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    } 
	}
    }
  /// that means that we just do one shot padded with 0
  if (filtered_signal_size>num_samples)
    {
      // read the data and then padd with 00000
      for (j = 0; j < num_samples; j++)
	{
	  filtered_signal[j] = channel_data[j];
	}
      for (j = num_samples; j < filtered_signal_size; j++)
	{
	  filtered_signal[j] =  0;
	}
      // do the fft forward, will give us an array of complex values
      fftw_execute(fft_plan_forward); // results is stored in out array
      // do the filtering, array out has a size of m
      for(j=0; j < m;j++)
	{
	  out[j][0]=out[j][0]*filter_function[j];
	  out[j][1]=out[j][1]*filter_function[j];
	}
      // reverse the fft
      fftw_execute(fft_plan_backward);
      // rescale the results by the factor of filtered_signal_size
      for (j=0;j < filtered_signal_size;j++)
	{
	  filtered_signal[j]=filtered_signal[j]/filtered_signal_size;
	}
      for (j=0; j < num_samples; j++)
	{
	  channel_data[j]=(short)filtered_signal[j];
	}
    }
  free(filter_function);
  fftw_destroy_plan(fft_plan_forward);
  fftw_destroy_plan(fft_plan_backward);
  fftw_free(filtered_signal); fftw_free(out);
  return 0;
}
/****************************************************************************
band_pass_filter_one_channel_fftw, for DOUBLE
Take the raw data from one channel, do the fft and then band pass filter 
uses the fftw code
*****************************************************************************/
int band_pass_filter_one_channel_fftw(char* prog_name, double* channel_data, int num_samples, int filtered_signal_size, int sampling_rate,double lower_pass, double higher_pass)
{
  /////////////////////////////////////////////////////////////////////////////////////////////////
  // Because FFTW3 works faster with n is a pow of 2              //
  // we need to do the entire channel in a few steps                //
  // use windows that overlap                                                   //
  // **********                                                   //
  //        **********                                            //
  //               ***********                                    //
  //                       ***********                            //
  //                                                              //
  // the overlap prevent the artefacts that occurs at the end of  //
  // the filtered segment                                         //
  //                                                              //
  // or if the segment is too short, then pad with 0              //
  //////////////////////////////////////////////////////////////////
  int i, j; // counters
  // checks for arguments
  if (num_samples <=0)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"num_samples should be larger than 0\n");
      return -1;
    }
  if (sampling_rate <=0 || sampling_rate>=100000)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"sampling_rate should be between 0 and 100000 Hz\n You gave %d\n",sampling_rate);
      return -1;
    }
  // should be a power of 2
  if (!(((filtered_signal_size | (filtered_signal_size - 1)) + 1) / 2 == filtered_signal_size))
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"filtered_signal_size should be a power of 2\nYou gave %d\n",filtered_signal_size);
      fprintf(stderr,"try one of the following values\n");
      for (i = 10; i < 18; i++)
	{
	  fprintf(stderr,"%d\n",(int)pow((double)2,(double)i));
	}	
      return -1; 
    }
  if(lower_pass <=0 || lower_pass>=sampling_rate/2)
    {
      // if lower_pass is set at 0, the filtered signal will be at 0
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"lower_pass needs to be between 0 and %d Hz\n You gave %lf\n",sampling_rate/2,lower_pass);
      return -1;
    }
  if(higher_pass > sampling_rate/2)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"higher_pass is larger than sampling_rate/2\n You gave %lf\n",higher_pass);
      return -1;
    }
  if(lower_pass >= higher_pass)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"lower_pass should be smaller than higher_pass\n You gave %lf as min and %lf as max\n",lower_pass,higher_pass);
      return -1;
    }
  // in fftw3, m has a different meaning than NR3
  // in fftw3 it is the size of the complex array returned by 
  // the fft
  int m = filtered_signal_size/2+1;
  int overlap; // size of overlap between two windows at one end
  if (filtered_signal_size < 10000)
    {
      overlap=filtered_signal_size/2; // to minimise artefacts
    }
  else
    {
      overlap=filtered_signal_size/3; 
    }
  int non_overlap=filtered_signal_size-overlap; // the beginning of window until overlap
  int window_end_chopped=overlap/2; //what will not be in the data in the end 
  int num_windows;
  double* filter_function; // kernel to do the filtering after the fft
  filter_function = (double*) malloc(sizeof(double)*m);
  fftw_complex *out; // complex array return by fft forward
  double* filtered_signal; // will go in and out of the fft
  fftw_plan fft_plan_forward; // plan to do fft forward,
  fftw_plan fft_plan_backward; 
  out= (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * filtered_signal_size);
  filtered_signal=(double*) fftw_malloc(sizeof(double) * filtered_signal_size);
  // create the plan to do the fft
  fft_plan_forward= fftw_plan_dft_r2c_1d(filtered_signal_size, filtered_signal, out,FFTW_MEASURE);
  fft_plan_backward= fftw_plan_dft_c2r_1d(filtered_signal_size, out, filtered_signal,FFTW_MEASURE);
  make_butterworth_filter(sampling_rate, // max freq is sr/2
			  m, // m
			  filter_function, // size m
			  lower_pass, // lower cut-off frequency
			  higher_pass); // higher cut-off frequency
  int start, end; // index for start and end of window
  if (num_samples>filtered_signal_size)// there is more than one window for the fft
    {
      // calculate the number of windows needed to fft channel //
      end=filtered_signal_size-window_end_chopped; // first window has that size
      num_windows=1;
      while (end < num_samples)
	{
	  end=end+non_overlap; // the subsequent windows are smaller because cut at both ends
	  num_windows++;
	}
      // loop and do fft and filtering for each window and then copy in 
      // channel data
      for (i = 0; i < num_windows; i++)
	{
	  if (i==0)
	    {
	      start=0;
	      end=filtered_signal_size-window_end_chopped;
	    }
	  if (i != num_windows-1&&i!=0)
	    {// not the last, not the first
	      start = (i * non_overlap)-window_end_chopped; // first window is window_end_chopped smaller than other
	      end = start + filtered_signal_size;
	    }
	  if (i== num_windows-1) // last block
	    {
	      // needs to be correct size but ends at the end of data
	      end = num_samples - 1;
	      start = end - filtered_signal_size;
	    }
	  // put the data into the vector
	  for (j = 0; j < filtered_signal_size; j++)
	    {
	      filtered_signal[j] =  channel_data[start+j];
	    }
	  // do the fft forward, will give us an array of complex values
	  fftw_execute(fft_plan_forward); // results is stored in out array
	  
	  // do the filtering, array out has a size of m
	  for(j=0; j < m;j++)
	    {
	      out[j][0]=out[j][0]*filter_function[j];
	      out[j][1]=out[j][1]*filter_function[j];
	    }
	  // reverse the fft
	  fftw_execute(fft_plan_backward);
	  // rescale the results by the factor of filtered_signal_size
	  for (j=0;j < filtered_signal_size;j++)
	    {
	      filtered_signal[j]=filtered_signal[j]/filtered_signal_size;
	    }
	  // copy the filtered data back to channel_data array
	  if (i==0 && i != num_windows-1) // first window but not last window
	    {
	      for (j = 0; j < filtered_signal_size-window_end_chopped; j++)
		{
		  // from beginning but not the end that will be in the next segment
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    }
	  if (i!=0 && i != num_windows-1) // middle window
	    {
	      for (j = window_end_chopped; j < filtered_signal_size - window_end_chopped; j++)
		{
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    }
	  if (i==num_windows-1) // last window
	    {
	      for (j = window_end_chopped; j <= filtered_signal_size; j++)
		{
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    } 
	}
    }
  /// that means that we just do one shot padded with 0
  if (filtered_signal_size>num_samples)
    {
      // read the data and then padd with 00000
      for (j = 0; j < num_samples; j++)
	{
	  filtered_signal[j] = channel_data[j];
	}
      for (j = num_samples; j < filtered_signal_size; j++)
	{
	  filtered_signal[j] =  0;
	}
      // do the fft forward, will give us an array of complex values
      fftw_execute(fft_plan_forward); // results is stored in out array
      // do the filtering, array out has a size of m
      for(j=0; j < m;j++)
	{
	  out[j][0]=out[j][0]*filter_function[j];
	  out[j][1]=out[j][1]*filter_function[j];
	}
      // reverse the fft
      fftw_execute(fft_plan_backward);
      // rescale the results by the factor of filtered_signal_size
      for (j=0;j < filtered_signal_size;j++)
	{
	  filtered_signal[j]=filtered_signal[j]/filtered_signal_size;
	}
      for (j=0; j < num_samples; j++)
	{
	  channel_data[j]=(short)filtered_signal[j];
	}
    }
  free(filter_function);
  fftw_destroy_plan(fft_plan_forward);
  fftw_destroy_plan(fft_plan_backward);
  fftw_free(filtered_signal); fftw_free(out);
  return 0;
}





int dual_band_pass_filter_one_channel_fftw(char* prog_name, short* channel_data, int num_samples, int filtered_signal_size, int sampling_rate, double lower_pass_1, double higher_pass_1, double lower_pass_2, double higher_pass_2)
{
  // this is exactly like band_pass_filter_one_channel_fftw() but with 
  // 2 filter functions instead of one
  int i,j;
  // checks for arguments
  if (num_samples <=0)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"num_samples should be larger than 0\n");
      return 1;
    }
  if (sampling_rate <=0 || sampling_rate>=48000)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"sampling_rate should be between 0 and 48000 Hz\n You gave %d\n",sampling_rate);
      return 1;
    }
  // should be a power of 2
  if (!(((filtered_signal_size | (filtered_signal_size - 1)) + 1) / 2 == filtered_signal_size))
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"filtered_signal_size should be a power of 2\nYou gave %d\n",filtered_signal_size);
      fprintf(stderr,"try one of the following values\n");
      for (i = 10; i < 18; i++)
	{
	  fprintf(stderr,"%d\n",(int)pow((double)2,(double)i));
	}	
      return 1; 
    }
  if(lower_pass_1 <=0 || lower_pass_1 >=sampling_rate/2)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"lower_pass needs to be between 0 and %d Hz\n You gave %lf\n",sampling_rate/2,lower_pass_1);
      return 1;
    }
  if(higher_pass_1 > sampling_rate/2)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"higher_pass is larger than sampling_rate/2\n You gave %lf\n",higher_pass_1);
      return 1;
    }
  if(lower_pass_1 >= higher_pass_1)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"lower_pass should be smaller than higher_pass\n You gave %lf as min and %lf as max\n",lower_pass_1,higher_pass_1);
      return 1;
    }
  if (filtered_signal_size < (1000/lower_pass_1)*sampling_rate/1000)
    {
      fprintf(stderr,"filtered_signal_size should be larger than (1000/lower_pass)*sampling_rate/1000)\n You gave %d\n",filtered_signal_size);
      return 1;
    }
    if(lower_pass_2 <=0 || lower_pass_2>=sampling_rate/2)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"lower_pass_2 needs to be between 0 and %d Hz\n You gave %lf\n",sampling_rate/2,lower_pass_2);
      return 1;
    }
  if(higher_pass_2 > sampling_rate/2)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"higher_pass_2 is larger than sampling_rate/2\n You gave %lf\n",higher_pass_2);
      return 1;
    }
  if(lower_pass_2 >= higher_pass_2)
    {
      fprintf(stderr,"%s: band_pass_filter_one_channel_fftw\n",prog_name);
      fprintf(stderr,"lower_pass_2 should be smaller than higher_pass_2\n You gave %lf as min and %lf as max\n",lower_pass_2,higher_pass_2);
      return 1;
    }
  if (filtered_signal_size < (1000/lower_pass_2)*sampling_rate/1000)
    {
      fprintf(stderr,"filtered_signal_size should be larger than (1000/lower_pass_2)*sampling_rate/1000)\n You gave %d\n",filtered_signal_size);
      return 1;
    }

  
  int m = filtered_signal_size/2+1;
  int overlap; // size of overlap between two windows at one end
  if (filtered_signal_size < 10000)
    {
      overlap=filtered_signal_size/2; // to minimise artefacts
    }
  else
    {
      overlap=filtered_signal_size/3; 
    }
  int non_overlap=filtered_signal_size-overlap; // the beginning of window until overlap
  int window_end_chopped=overlap/2; //what will not be in the data in the end 
  int num_windows;
  double* filter_function; // kernel to do the filtering after the fft
  double* filter_function_1; // kernel to do the filtering after the fft
  filter_function = (double*) malloc(sizeof(double)*m);
  filter_function_1 = (double*) malloc(sizeof(double)*m);
  fftw_complex *out; // complex array return by fft forward
  double* filtered_signal; // will go in and out of the fft
  fftw_plan fft_plan_forward; // plan to do fft forward,
  fftw_plan fft_plan_backward; 
  out= (fftw_complex*) fftw_malloc(sizeof(fftw_complex) * filtered_signal_size);
  filtered_signal=(double*) fftw_malloc(sizeof(double) * filtered_signal_size);
  // create the plan to do the fft
  fft_plan_forward= fftw_plan_dft_r2c_1d(filtered_signal_size, filtered_signal, out,FFTW_MEASURE);
  fft_plan_backward= fftw_plan_dft_c2r_1d(filtered_signal_size, out, filtered_signal,FFTW_MEASURE);
  make_butterworth_filter(sampling_rate, // max freq is sr/2
			  m, // m
			  filter_function, // size m
			  lower_pass_1, // lower cut-off frequency
			  higher_pass_1); // higher cut-off frequency
  make_butterworth_filter(sampling_rate, // max freq is sr/2
			  m, // m
			  filter_function_1, // size m
			  lower_pass_2, // lower cut-off frequency
			  higher_pass_2); // higher cut-off frequency

  int start, end; // index for start and end of window
  
  if (num_samples>filtered_signal_size)// there is more than one window for the fft
    {
      // calculate the number of windows needed to fft channel //
      end=filtered_signal_size-window_end_chopped; // first window has that size
      num_windows=1;
      while (end < num_samples)
	{
	  end=end+non_overlap; // the subsequent windows are smaller because cut at both ends
	  num_windows++;
	}
      // loop and do fft and filtering for each window and then copy in 
      // channel data
      for (i = 0; i < num_windows; i++)
	{
	  if (i==0)
	    {
	      start=0;
	      end=filtered_signal_size-window_end_chopped;
	    }
	  if (i != num_windows-1&&i!=0)
	    {// not the last, not the first
	      start = (i * non_overlap)-window_end_chopped; // first window is window_end_chopped smaller than other
	      end = start + filtered_signal_size;
	    }
	  if (i== num_windows-1) // last block
	    {
	      // needs to be correct size but ends at the end of data
	      end = num_samples - 1;
	      start = end - filtered_signal_size;
	    }
	  // put the data into the vector
	  for (j = 0; j < filtered_signal_size; j++)
	    {
	      filtered_signal[j] =  channel_data[start+j];
	    }
	  // do the fft forward, will give us an array of complex values
	  fftw_execute(fft_plan_forward); // results is stored in out array
	  
	  // do the filtering, array out has a size of m
	  for(j=0; j < m;j++)
	    {
	      // these two lines should be tested,
	      // why is there is a + there, would * make more sense????
	      // if change is require, there is another place the change needs to be
	      // done, a bit below 
	      out[j][0]=out[j][0]*(filter_function[j]+filter_function_1[j]); 
	      out[j][1]=out[j][1]*(filter_function[j]+filter_function_1[j]);
	    }
	  // reverse the fft
	  fftw_execute(fft_plan_backward);
	  // rescale the results by the factor of filtered_signal_size
	  for (j=0;j < filtered_signal_size;j++)
	    {
	      filtered_signal[j]=filtered_signal[j]/filtered_signal_size;
	    }
	  // copy the filtered data back to channel_data array
	  if (i==0 && i != num_windows-1) // first window but not last window
	    {
	      for (j = 0; j < filtered_signal_size-window_end_chopped; j++)
		{
		  // from beginning but not the end that will be in the next segment
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    }
	  if (i!=0 && i != num_windows-1) // middle window
	    {
	      for (j = window_end_chopped; j < filtered_signal_size - window_end_chopped; j++)
		{
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    }
	  if (i==num_windows-1) // last window
	    {
	      for (j = window_end_chopped; j <= filtered_signal_size; j++)
		{
		  channel_data[start+j] = (short)filtered_signal[j];
		}
	    } 
	}
    }
  /// that means that we just do one shot padded with 0
  if (filtered_signal_size>num_samples)
    {
      // read the data and then padd with 00000
      for (j = 0; j < num_samples; j++)
	{
	  filtered_signal[j] = channel_data[j];
	}
      for (j = num_samples; j < filtered_signal_size; j++)
	{
	  filtered_signal[j] =  0;
	}
      // do the fft forward, will give us an array of complex values
      fftw_execute(fft_plan_forward); // results is stored in out array
      // do the filtering, array out has a size of m
      for(j=0; j < m;j++)
	{
	  out[j][0]=out[j][0]*(filter_function[j]+filter_function_1[j]);
	  out[j][1]=out[j][1]*(filter_function[j]+filter_function_1[j]);
	}
      // reverse the fft
      fftw_execute(fft_plan_backward);
      // rescale the results by the factor of filtered_signal_size
      for (j=0;j < filtered_signal_size;j++)
	{
	  filtered_signal[j]=filtered_signal[j]/filtered_signal_size;
	}
      for (j=0; j < num_samples; j++)
	{
	  channel_data[j]=(short)filtered_signal[j];
	}
    }
  free(filter_function);
  free(filter_function_1);
  fftw_destroy_plan(fft_plan_forward);
  fftw_destroy_plan(fft_plan_backward);
  fftw_free(filtered_signal); fftw_free(out);
  return 0;
}




/*****************************************************************************
band_pass_filter
Take the fft of recorded data and only keep the oscillations between
low_limit and high_limit frequencies.

Use a butterworth_filter to remove the frequencies outside the band

kevin allen
13.11.2009
*****************************************************************************/
void band_pass_filter(VecDoub_IO  &fft_data, double low_limit, double high_limit, int sampling_rate)
{  
  // frequencies are from 0 to Nyquist_critical_frequency
  int size = fft_data.size();
  int filter_length=size/2;
  double* filter_function;
  filter_function = new double [filter_length];
  make_butterworth_filter(sampling_rate, // max freq is sr/2
			  filter_length, //
			  filter_function, // 
			  low_limit, // lower cut-off frequency
			  high_limit); // higher cut-off frequency
  int i = 0;
  for( int j = 0; j < filter_length; j++)
    {
      fft_data[i]=fft_data[i]*filter_function[j]; // real-valued first components of the complex transform
      fft_data[i+1]=fft_data[i+1]*filter_function[j]; // last components of the complex transform
      i=i+2; // increas by 2 because this is a complex number
    }
  delete[] filter_function;
}


/*****************************************************************************
band_pass_filter_one_channel
Take the raw data form one channel, do the fft, and then band pass filter the 
data
The output is in channel_data
12.10.09
kevin allen
****************************************************************************/
int band_pass_filter_one_channel(string prog_name, short* channel_data, int num_samples, int m, int sampling_rate, double lower_pass, double higher_pass)
{
  //////////////////////////////////////////////////////////////////
  // Because FFT only works with n is a pow of 2(2 4 8 16 etc...) //
  // we need to do the entire channel in a few steps              //
  // use windows that overlap                                     //
  // **********                                                   //
  //        **********                                            //
  //               ***********                                    //
  //                       ***********                            //
  //                                                              //
  // or if the segment is too short, then pad with 0              //
  //////////////////////////////////////////////////////////////////
  // m is the size of the data segment to send to fft and filtering
  // m must be a power of 2
  if (!(((m | (m - 1)) + 1) / 2 == m))
    {
      cerr << prog_name << " m should be a power of 2\n";
      cerr << "try...\n";
      for (int i = 10; i < 16; i++)
	{
	  cerr << (int)pow((double)2,(double)i) << '\n';
	}	
      cerr << "for example\n";
      return 1; 
    }
  //variables for the size of the window for the fft
  int overlap; // size of overlap between two windows at one end
  if (m < 10000)
    {
      overlap=m/2; // to minimise artefacts
    }
  else
    {
      overlap=m/3; 
    }
  int non_overlap=m-overlap; // the beginning of window until overlap
  int window_end_chopped=overlap/2; //what will not be in the data in the end 
  int num_windows;
  VecDoub_IO dat(m); // array to fft
  int start; // index for start of window
  int end; // index for end of the window
  
  if (sampling_rate < 0)
    {
      cerr << prog_name << " sampling rate should be larger than 0\n";
      cerr <<  "band_pass_filter_one_channel() in filter.h\n" ;
      return 1;
    }
  if (lower_pass < 0 || lower_pass > sampling_rate/2)
    {
      cerr << prog_name << " lower_pass should be between 0 and " << sampling_rate/2 << "\n";
      cerr <<  "band_pass_filter_one_channel in filter.h\n" ;
      return 1;
    }
  if (higher_pass < lower_pass || higher_pass > sampling_rate/2)
    {
      cerr << prog_name << " higher_pass should be between " << lower_pass << " and " << sampling_rate/2 << "\n";
      cerr << "is " << higher_pass << '\n';
      cerr <<  "band_pass_filter_one_channel in filter.h\n" ;
      return 1;
    }
  if ((1/lower_pass)*sampling_rate > m/2)
    {
      cerr << prog_name <<  "m is relatively small compare to lower_pass_limit\n"
	   << "this will probably cause artefacts in the filtered data\n"
	   << "m: " << m << " lower_pass: " << lower_pass << '\n'
	   << "band_pass_filter_one_channel in filter.h\n"
	   << "consider increasing the value of m\n";
    }
  if (num_samples>m)
    {
      // there is more than one window for the fft
      // calculate the number of windows needed to fft channel //
      end=m-window_end_chopped; // first window has that size
      num_windows=1;
      while (end < num_samples)
	{
	  end=end+non_overlap; // the subsequent windows are smaller because cut at both end
	  num_windows++;
	}
      // loop and do fft and filtering for each window and then copy in 
      // channel data
      for (int i = 0; i < num_windows; i++)
	{
	  if (i==0)
	    {
	      start=0;
	      end=m-window_end_chopped;
	    }
	  if (i != num_windows-1&&i!=0)
	    {// not the last, not the first
	      start = (i * non_overlap)-window_end_chopped; // first window is window_end_chopped smaller than other
	      end = start + m;
	    }
	  if (i== num_windows-1) // last block
	    {
	      // needs to be correct size but ends at the end of data
	      end = num_samples - 1;
	      start = end - m;
	    }
	  // put the data into the vector
	  for (int j = 0; j < m; j++)
	    {
	      dat[j] =  channel_data[start+j];
	    }
	  
	  // do FFT of first block //
	  realft(dat,1);
	  /// filter first block
	  band_pass_filter(dat,lower_pass,higher_pass,sampling_rate);
	  // do the -1 FFT
	  realft(dat,-1);
	  
	  // copy the filtered data
	  // need to do *2/m to get back the filtered data
	  if (i==0 && i != num_windows-1) // first window but not last window
	    {
	      for (int j = 0; j < m-window_end_chopped; j++)
		{
		  // from beginning but not the end that will be in the next segment
		  channel_data[start+j] = (short)(dat[j]*2/m);
		}
	    }
	  
	  if (i!=0 && i != num_windows-1) // middle window
	    {
	      for (int j = window_end_chopped; j < m - window_end_chopped; j++)
		{
		  channel_data[start+j] = (short)(dat[j]*2/m);
		}
	    }
	  if (i==num_windows-1) // last window
	    {
	      for (int j = window_end_chopped; j <= m; j++)
		{
		  channel_data[start+j] = (short)(dat[j]*2/m);
		}
	    } 
	}
    }
  /// that means that we just do one shot padded with 0
  if (m>num_samples)
    {
      // read the data and then padd with 00000
      for (int j = 0; j < num_samples; j++)
	{
	  dat[j] =  channel_data[j];
	}
      for (int j = num_samples; j < m; j++)
	{
	  dat[j] =  0;
	}
            
      // do FFT of first block //
      realft(dat,1);
      /// filter first block
      band_pass_filter(dat,lower_pass,higher_pass,sampling_rate);
      // do the -1 FFT
      realft(dat,-1);

      for (int j = 0; j < num_samples; j++)
	{
	  channel_data[j]=(short)(dat[j]*2/m);;
	}
    }
  return 0;
}

void dual_band_pass_filter(VecDoub_IO  &fft_data, double low_limit_1, double high_limit_1,double low_limit_2,double high_limit_2, int sampling_rate)
{  
  // frequencies are from 0 to Nyquist_critical_frequency
  int size = fft_data.size();
  int filter_length=size/2;
  double* filter_function_1;
  double* filter_function_2;
  filter_function_1 = new double [filter_length];
  filter_function_2 = new double [filter_length];
  make_butterworth_filter(sampling_rate, // max freq is sr/2
			  filter_length, //
			  filter_function_1, // 
			  low_limit_1, // lower cut-off frequency
			  high_limit_1); // higher cut-off frequency
  make_butterworth_filter(sampling_rate, // max freq is sr/2
			  filter_length, //
			  filter_function_2, // 
			  low_limit_2, // lower cut-off frequency
			  high_limit_2); // higher cut-off frequency
  int i = 0;
  for( int j = 0; j < filter_length; j++)
    {
      fft_data[i]=fft_data[i]*(filter_function_1[j]+filter_function_2[j]); // real-valued first components of the complex transform
      fft_data[i+1]=fft_data[i+1]*(filter_function_1[j]+filter_function_2[j]); // last components of the complex transform
      i=i+2; // increas by 2 because this is a complex number
    }
  delete[] filter_function_1;
  delete[] filter_function_2;
}

//// the next two functions is to make dual-band pass filtering ////
int dual_band_pass_filter_one_channel(string prog_name, short* channel_data, int num_samples, int m, int sampling_rate, double lower_pass_1, double higher_pass_1, double lower_pass_2, double higher_pass_2)
{
  if (!(((m | (m - 1)) + 1) / 2 == m))
    {
      cerr << prog_name << " m should be a power of 2\n";
      cerr << "try...\n";
      for (int i = 10; i < 16; i++)
	{
	  cerr << (int)pow((double)2,(double)i) << '\n';
	}	
      cerr << "for example\n";
      return 1; 
    }
  //variables for the size of the window for the fft
  int overlap; // size of overlap between two windows at one end
  if (m < 10000)
    {
      overlap=m/2; // to minimise artefacts
    }
  else
    {
      overlap=m/3; 
    }
  int non_overlap=m-overlap; // the beginning of window until overlap
  int window_end_chopped=overlap/2; //what will not be in the data in the end 
  int num_windows;
  VecDoub_IO dat(m); // array to fft
  int start; // index for start of window
  int end; // index for end of the window
  
  if (sampling_rate < 0)
    {
      cerr << prog_name << " sampling rate should be larger than 0\n";
      cerr <<  "dual_band_pass_filter_one_channel() in filter.h\n" ;
      return 1;
    }
  if (lower_pass_1 < 0 || lower_pass_1 > sampling_rate/2)
    {
      cerr << prog_name << " lower_pass should be between 0 and " << sampling_rate/2 << "\n";
      cerr <<  "dual_band_pass_filter_one_channel in filter.h\n" ;
      return 1;
    }
  if (lower_pass_2 < 0 || lower_pass_2 > sampling_rate/2)
    {
      cerr << prog_name << " lower_pass_1 should be between 0 and " << sampling_rate/2 << "\n";
      cerr <<  "dual_band_pass_filter_one_channel in filter.h\n" ;
      return 1;
    }
  if (higher_pass_1 < lower_pass_1 || higher_pass_1 > sampling_rate/2)
    {
      cerr << prog_name << " higher_pass should be between " << lower_pass_1 << " and " << sampling_rate/2 << "\n";
      cerr << "is " << higher_pass_1 << '\n';
      cerr <<  "dual_band_pass_filter_one_channel in filter.h\n" ;
      return 1;
    }
  if (higher_pass_2 < lower_pass_2 || higher_pass_2 > sampling_rate/2)
    {
      cerr << prog_name << " higher_pass should be between " << lower_pass_2 << " and " << sampling_rate/2 << "\n";
      cerr << "is " << higher_pass_2 << '\n';
      cerr <<  "dual_band_pass_filter_one_channel in filter.h\n" ;
      return 1;
    }
  if ((1/lower_pass_1)*sampling_rate > m/4)
    {
      cerr << prog_name <<  "m is relatively small compare to lower_pass_limit\n"
	   << "this will probably cause artefacts in the filtered data\n"
	   << "m: " << m << " lower_pass: " << lower_pass_1 << '\n'
	   << "dual_band_pass_filter_one_channel in filter.h\n"
	   << "consider increasing the value of m\n";
    }
  if ((1/lower_pass_2)*sampling_rate > m/4)
    {
      cerr << prog_name <<  "m is relatively small compare to lower_pass_limit\n"
	   << "this will probably cause artefacts in the filtered data\n"
	   << "m: " << m << " lower_pass: " << lower_pass_2 << '\n'
	   << "dual_band_pass_filter_one_channel in filter.h\n"
	   << "consider increasing the value of m\n";
    }
  if (num_samples>m)
    {
      // there is more than one window for the fft
      // calculate the number of windows needed to fft channel //
      end=m-window_end_chopped; // first window has that size
      num_windows=1;
      while (end < num_samples)
	{
	  end=end+non_overlap; // the subsequent windows are smaller because cut at both end
	  num_windows++;
	}
      // loop and do fft and filtering for each window and then copy in 
      // channel data
      for (int i = 0; i < num_windows; i++)
	{
	  if (i==0)
	    {
	      start=0;
	      end=m-window_end_chopped;
	    }
	  if (i != num_windows-1&&i!=0)
	    {// not the last, not the first
	      start = (i * non_overlap)-window_end_chopped; // first window is window_end_chopped smaller than other
	      end = start + m;
	    }
	  if (i== num_windows-1) // last block
	    {
	      // needs to be correct size but ends at the end of data
	      end = num_samples - 1;
	      start = end - m;
	    }
	  // put the data into the vector
	  for (int j = 0; j < m; j++)
	    {
	      dat[j] =  channel_data[start+j];
	    }
	  
	  // do FFT of first block //
	  realft(dat,1);
	  /// filter first block
	  dual_band_pass_filter(dat,lower_pass_1,higher_pass_1,lower_pass_2,higher_pass_2,sampling_rate);
	  // do the -1 FFT
	  realft(dat,-1);
	  
	  // copy the filtered data
	  // need to do *2/m to get back the filtered data
	  if (i==0 && i != num_windows-1) // first window but not last window
	    {
	      for (int j = 0; j < m-window_end_chopped; j++)
		{
		  // from beginning but not the end that will be in the next segment
		  channel_data[start+j] = (short)(dat[j]*2/m);
		}
	    }
	  
	  if (i!=0 && i != num_windows-1) // middle window
	    {
	      for (int j = window_end_chopped; j < m - window_end_chopped; j++)
		{
		  channel_data[start+j] = (short)(dat[j]*2/m);
		}
	    }
	  if (i==num_windows-1) // last window
	    {
	      for (int j = window_end_chopped; j <= m; j++)
		{
		  channel_data[start+j] = (short)(dat[j]*2/m);
		}
	    } 
	}
    }
  /// that means that we just do one shot padded with 0
  if (m>num_samples)
    {
      // read the data and then padd with 00000
      for (int j = 0; j < num_samples; j++)
	{
	  dat[j] =  channel_data[j];
	}
      for (int j = num_samples; j < m; j++)
	{
	  dat[j] =  0;
	}
      // do FFT of first block //
      realft(dat,1);
      /// filter first block
      dual_band_pass_filter(dat,lower_pass_1,higher_pass_1,lower_pass_2,higher_pass_2,sampling_rate);
      // do the -1 FFT
      realft(dat,-1);
      for (int j = 0; j < num_samples; j++)
	{
	  channel_data[j]=(short)(dat[j]*2/m);;
	}
    }
  return 0;
}
bool convolution(double* signal, 
		 double* response, 
		 int size,
		 int sign, 
		 double* conv)
{
  VecDoub_IO s(size);
  VecDoub_IO r(size);
  VecDoub_O c(size);
  for(int i = 0; i < size; i++)
    {
      s[i]=signal[i];
      r[i]=response[i];
    }
  convlv(s,r,sign,c);
  for(int i = 0; i < size; i++)
    {
      conv[i]=c[i];
    }
  return true;
}
bool vector_correlation(double* signal, 
			double* response, 
			int size,
			double* corr)
{
  VecDoub_IO s(size);
  VecDoub_IO r(size);
  VecDoub_O c(size);
  for(int i = 0; i < size; i++)
    {
      s[i]=signal[i];
      r[i]=response[i];
    }
  correl(s,r,c);
  for(int i = 0; i < size; i++)
    {
      corr[i]=c[i];
    }
  return true;
}
