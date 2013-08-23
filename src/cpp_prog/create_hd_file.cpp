/***************************************************************
Name: create_hd_file
Purpose:	read the trk file to get the head direction data 
                each frame captured
                  
                interpolate missing points (only for small missing seg of 10 frames) 

                print output to cout

File needed : filebase.trk
Output : the spots file in the std::cout

***************************************************************/

#include <iostream>
#include <string>
#include <fstream>
#include <assert.h>
#include <cstdlib>

using namespace std;


string file_base = "file_base";
int *data;
int* hd; // store data from trk file
int *hd_spots;
int length_spots; // length of the spots file
string trk_file_name;
ifstream trk_file;

int length = 0; // length of the file in byte
int int_per_sample = 21; // in the trk file
int data_index_hd = 10; // index in trk file
int num_samples = 0;
int num_errors = 0;
float percent_error = 0;

void interpolate_data_circular(int num_samples, int array[]);


////////////////////////////////////////////////////////////////
//
// main function
//
////////////////////////////////////////////////////////////////
int main(int argc, char *argv[])
{
 if (argc != 2)
	{
	cerr << '\n';
	cerr << "create_hd_file takes 2 arguments which are the " << '\n'
	     << "prog name, the filebase" << '\n';
 	cerr << "Here is an example : create_hd_file jc-0504_01" << '\n';
	cerr << '\n';
	return (1);
 }

 file_base = argv[1];
 trk_file_name = file_base + ".trk";

//// opening the trk file ////
 trk_file.open(trk_file_name.c_str(), std::ios::in | std::ios::binary);
 if (trk_file.fail())
{
  std::cerr << "Unable to open the file: " << trk_file_name << '\n';
  return(1);
}

// get length of file

trk_file.seekg (0, ios::end);
length = trk_file.tellg(); 
trk_file.seekg (0, ios::beg);
num_samples = length/(int_per_sample * 4);


// allocate memory
data = new int[length]; // store the data from the trk file, divided by 4 since an int is 4 bytes
hd = new int [num_samples];  	// store the head direction from trk file
// read the file into the array data
trk_file.read((char*)data, length);
if (trk_file.bad())
{
	cerr << "Unable to read " << trk_file_name << '\n'; 
	return(1);
}
trk_file.close();

// get the hd and y
int max_series_error = 0;
int series_error = 0;
for (int i = 0; i < num_samples; i++)
{
  hd[i] = data[(int_per_sample * i) + data_index_hd];
  if (hd[i] == -1)
  {
	num_errors++;
	series_error++;
	if (series_error > max_series_error)
	{
		max_series_error = series_error;
	}
  }
  else
  {
  	series_error = 0;
  }
} 

percent_error =(float)num_errors/num_samples*100;
cerr << "longest series of -1 in "
  << trk_file_name << ": "
  << max_series_error
  << '\n';
cerr << "percentage at -1 in "
  << trk_file_name << ": " 
  << percent_error
  << '\n';


delete[] data; // free memory
data = NULL;

// smooth the data if you want 
interpolate_data_circular(num_samples, hd);


// output the data 

for (int i = 0; i < num_samples; i++)
{
 cout << hd[i] << '\n';
}


delete[] hd;
hd = NULL;
return(0);
}


////////////////////////////////////////////////////////////////////
//		interpolating function for circular data        ////
//   								////
////////////////////////////////////////////////////////////////////
void interpolate_data_circular(int num_samples, int array[])
{
  int valid_after;
  int valid_before;
  int go_backward;
  int go_forward;
  int max_length_ep = 10; // maximum lenght of a -1 series that will be interpolated
  int deg_difference;

  for(int i = 0; i < num_samples; i++)
    {
      if (array[i] != -1)
	{} // valid data nothing to do
      else // if there is a -1 
	{
	  int j = i;

	  if (i == 0) // first sample of the tracking file
	    {
	      do
		{
		  j++;
		} while ((array[j] == -1) && (j < num_samples));
	      
	      if ((j-i) < max_length_ep) // assign the first valid value
		{
		  array[i] = array[j];
		}
	    }
	  
	  if(i == num_samples - 1) // last sample or trk file 
	    {
	      do
		{	
		  j--;
		} while ((array[j] == -1) && (j > 0));
	      
	      if ((i-j) < max_length_ep) // interpolate only if there is less than 10 samples at -1
		{
		  array[i] = array[j];
		}
	    }
	  


	  // for data point in the middle of the trk file
	  if (( i > 0) && ( i < num_samples -1 ))
	    {
	      go_backward = 1;
	      go_forward = 1;
	      valid_before = -1;
	      valid_after = -1;
	      
	      j = i;
	      // search for valid previous sample
	      do
		{
		  j--;
		  go_backward++;
		} while ((array[j] == -1) && (j > 0));
	      valid_before = array[j];
	      
	      j = i;
	      // search for  valid next sample
	      do
		{
		  j++;
		  go_forward++;
		  
		} while ((array[j] == -1) && (j > 0));
	      valid_after = array[j];
	      
	      // if no valid before, use valid after
	      if ((valid_before == -1) &&(valid_after != -1))
		{
		  if (go_forward < max_length_ep)
		    {
		      array[i] = valid_after;
		    }
		}			
	      // if no valid after, use valid before
	      if ((valid_after == -1) && (valid_before != -1))
		{
		  if(go_backward < max_length_ep)
		    {
		      array[i] = valid_before;
		    }
		}
	      
	      // if no valid samples in the file...
	      if ((valid_after == -1) && (valid_before == -1))
		{
		  array[i] = -1;
		}
	      
	      // if found a valid after and before
	      if ((valid_after != -1) && (valid_before != -1))	
		{
		  if ((go_forward + go_backward) < max_length_ep)  // check for the max length of extrapolation
		    {
		      deg_difference=valid_after-valid_before;
		      if (deg_difference<-180)
			{
			  valid_after=valid_after+360;
			  deg_difference=valid_after-valid_before;
			}
		      if (deg_difference>180)
			{
			  valid_before=valid_before+360;
			  deg_difference=valid_after-valid_before;
			}

		      array[i] = valid_before + (deg_difference
						 /(go_forward + go_backward - 2));
		      
		      if (array[i] > 360)
			{
			  array[i] = array[i] - 360;
			}
		      if (array[i] < 0)
			{
			  array[i] = array[i] + 360;
			}

		    }
		}
	    }
	}
    }
}

 
