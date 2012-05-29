/***************************************************************************
CLASS:   read_data_file

AUTHOR: kevin allen, January 2008

PURPOSE: -read binary files and get the information from it
         -these files are often bigger than the computer memory so it
          take care of reading blocks of it if needed
         -can output only one channel at a time


****************************************************************************/
#include <iostream>
#include <string>
#include <fstream>
using namespace std;
class read_data_file
{
private:
 	
  /****************************************************************
   *************variables related to the file**********************
   ***************************************************************/
  string file_name;
  string output_file_name;
  string file_extention;
  bool file_format_ok; // flag that says if the file is supported
  int file_is_ok; // 0 if file is open  or  1 if fail to open
  ifstream file;
  ofstream ofile;
  int sampling_rate; // sampling rate is in samples per second
  int bytes_per_data_point; // sizeof(short int) in Csicsvari lab
  off_t max_file_size_bytes;	// maximum size of the file to be process
        			// (in bytes)
  off_t file_size; 	        // length of the file in bytes
  long num_samples_in_file; 	// file_length/byte_per_sample
  long num_data_in_file;	// total number of data point in file
				// file_length/bytes_per_data_point



  /****************************************************************
   **************** var for blocks ********************************
   ***************************************************************/
  int num_blocks;		// num_blocks for that file
  int max_block_size_bytes;	   // maximum size in bytes of a block to be read
  int block_size;		// size of the block in bytes
  int remaining_block_size; // the last block to read the file
                            // (in bytes)
  int remaining_samples;
  int num_samples_in_block;	// in the current loaded block
  int num_samples_in_complete_block; // in a fully loaded block
  int num_data_in_block;  // size of the block in memory
  long int start_index;
  int block_index;
  bool memory_data_allocated;
  int beg_index_loaded_block;
  int end_index_loaded_block;
	  
  /*****************************************************************
   **************  more general variables **************************
   ****************************************************************/
  int num_channels;             // number of channels in the data
  int bytes_per_sample; 	// number of bytes per sample
                                // num_channels * bytes_per_data_point
  int data_size;                // size of the data in data pointer.
  short int* read_data;      // pointer to store the data from file

  /*****************************************************************
   ****************** private functions ****************************
   ****************************************************************/

  void set_block_parameters();
  void load_block();
  void load_block(long int StartIndex, int Length);
  void load_block(short * DataNotMember, long int StartIndex, int Length);
  void load_dat_channel(int ChannelNo);
  void print_file_channel(int channel_no);
  void put_channel_in_block(int ChannelNo, short int* one_channel);
  void extract_channel_from_block(int ChannelNo, short int* one_channel);

 
public:

  /*****************************************************************
   ****************** public functions *****************************
   ****************************************************************/
  // constructors
  read_data_file(string FileName,int NumChannels,int SamplingRate);
  read_data_file();
  // deconstructor
  ~read_data_file();
  int get_file_is_ok();
  int get_sampling_rate();
  void set_file_parameters(string FileName,int NumChannels, int SamplingRate);
  int get_num_samples_in_file();
  long get_file_size();
  void print_file_parameters();
  void print_block_parameters();
  // get the data from one recording channel into an array
  void get_data_one_channel(int ChannelNo,short* Data, int Size); // from index 0 to Size
  void get_data_one_channel(int ChannelNo,short* Data, int StartIndex, int EndIndex); // from index StartIndex to EndIndex
  void get_data_all_channels(short* Data,int StartIndex, int EndIndex); // Start and End index are in samples
  // print a file in which all the channels were referenced by a given channel
  void save_differential_recording_file(int RefChannelNo, string filename);
  void save_shorter_recording_file(int num_samples_new_file, string filename);
};

