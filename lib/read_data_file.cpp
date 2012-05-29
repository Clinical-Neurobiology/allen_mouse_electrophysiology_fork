/* read_data_file

PURPOSE: implementation of the read_data_file class to read data file

******************************************************************************/

#include <string>
#include <iostream>
#include <sstream>
#include <fstream>
#include "read_data_file.h"

using namespace std;

/////////////////////// constructors ////////////////////////////
read_data_file::read_data_file(string FileName,int NumChannels, int SamplingRate)
{

  /// the file has 16 bits per samples
  bytes_per_data_point = sizeof(short int);
  max_file_size_bytes = 4000000000; // deal with files smaller or equal to 4gb
  max_block_size_bytes = 100000000; // load  100 mb per block
   ///////////////////// initialise var to 0 //////////////////
  /// var for file
  file_size = 0;
  num_data_in_file = 0;
  memory_data_allocated = false;
  num_samples_in_file = 0;
  num_data_in_file = 0;
  /// var for block ///
  num_blocks = 0;
  block_size = 0;
  remaining_block_size = 0;
  num_samples_in_block = 0;
  num_data_in_block = 0;
  set_file_parameters(FileName,NumChannels,SamplingRate);
}

read_data_file::read_data_file()
{
  bytes_per_data_point = sizeof(short int);
  max_file_size_bytes = 4000000000; // deal with files smaller or equal to 4gb
  max_block_size_bytes = 100000000; // load  100 mb per block
  ///////////////////// initialise var to 0 //////////////////
  /// var for file
  file_size = 0;
  num_data_in_file = 0;
  memory_data_allocated = false;
  num_samples_in_file = 0;
  num_data_in_file = 0;
  /// var for block ///
  num_blocks = 0;
  block_size = 0;
  remaining_block_size = 0;
  num_samples_in_block = 0;
  num_data_in_block = 0;
}


read_data_file::~read_data_file()
{
  if (memory_data_allocated == true)
    {
      delete[] read_data;
    }
}
void read_data_file::set_file_parameters(string FileName,int NumChannels, int SamplingRate)
{
  file_name = FileName;
  num_channels = NumChannels;
  if (num_channels < 0)
    {
      cerr << "read_data_file::set_file_parameters(string,int,int) \n"
	   << "num_channles < 0: " << num_channels << '\n';
      file_format_ok=false;
      return;
    }
  bytes_per_sample = bytes_per_data_point * num_channels;
  sampling_rate=SamplingRate;
  if (sampling_rate<0)
    {
      cerr << "read_data_file::set_file_parameters(string,int,int) \n"
	   << "sampling rate should be more than 0: " << sampling_rate << "\n";
      file_format_ok = false;
      return;
    }
  
  ifstream file;
  file.open(file_name.c_str(), std::ios::in | std::ios::binary);
  if (file.fail())
    {
      cerr << "Unable to open " << file_name << '\n';
      cerr << "read_data_file::set_file_parameters(string,int,int)\n";
      file_format_ok = false;
      file_is_ok=1;
      return;
    }
  else
    {
      file_is_ok=0;
    }
  // get the size of the file
  file.seekg(0, ios::end);
  file_size = file.tellg();
  file.seekg(0,ios::beg);
  num_data_in_file = file_size/bytes_per_data_point;
  // make sure it is an integer number
  if ((num_data_in_file/1)-(((int)num_data_in_file)/1) != 0)
    {
      cerr << "num_data_in_file is not an integer" << '\n';
      cerr << "read_data_file::set_file_parameters\n";
      file_format_ok = false;
      return;
    }
  num_samples_in_file = num_data_in_file/num_channels;
  // make sure that all the samples are complete
  if((num_samples_in_file/1)-(((int)num_samples_in_file)/1) != 0)
    {
      cerr << "num_samples_in_file is not an integer" << '\n';
      cerr << "read_data_file::set_file_parameters\n";
      file_format_ok = false;
      return;
    }
  file_format_ok=true;
  set_block_parameters();
  return ;
}

void read_data_file::set_block_parameters()
{
  // if file type not supported, do nothing
  if(file_format_ok == false)
    {return;}
  // get the block_size
  num_samples_in_complete_block=max_block_size_bytes/bytes_per_sample;
  block_size = num_samples_in_complete_block * bytes_per_sample;
  block_index = -1;
  // allocate memory to load a block from from the data file...
  if (memory_data_allocated==false)
    {
      read_data = new short int[block_size];
      memory_data_allocated = true;
    }
}


void read_data_file::load_block()
{
  block_index++; // will be 0 when first called
  // move to the right position in file
  file.seekg(start_index);
  // check if near the end of the file
  if (file_size - start_index >= block_size)
    {
      // get a normal block
      file.read((char*)read_data,block_size);
      num_samples_in_block = block_size/bytes_per_sample;
    }
  else
    {
      // get a smaller block
      file.read((char*)read_data,file_size - start_index);
      num_samples_in_block = (file_size - start_index) / bytes_per_sample;
    }
  /// should implement a check for the file operation
}


void read_data_file::load_block(long int StartIndex, int Length)
{
  // try to open the file
  ifstream file;
  file.open(file_name.c_str(), std::ios::in | std::ios::binary);
  if (file.fail())
    {
      cerr << "Unable to open " << file_name << '\n';
      return;
    }	
  if (bytes_per_sample <=0)
    {
      cerr 	<< "bytes_per_sample <= 0" << '\n';	
      cerr 	<< "read_data_file.load_block(...)" << '\n';
      return;
    }
  
  if (file_size %  bytes_per_sample != 0)
    {
      cerr 	<< "The size of the file can't be divided by "
		<< bytes_per_sample << '\n';
      cerr << "void read_data_file::load_block(long int StartIndex, int Length)" << '\n';
      return;
    }
  
  if (file_size > max_file_size_bytes)
    {
      cerr 	<< "The file is too big" << '\n';
      cerr	<< "max_file_length: " << max_file_size_bytes << '\n';
      cerr << "void read_data_file::load_block(long int StartIndex, int Length)" << '\n';
      return;
    }
  
  if (num_channels <= 0)
    {
      cerr << "num_channels <=0" << '\n';
      cerr << "read_data_file.load_blokd(...)" << '\n';
      return;
    }
  
  if (bytes_per_data_point <= 0)
    {
      cerr << "bytes_per_data_point <= 0" << '\n';
      cerr << "read_data_file.load_block(...)" <<'\n';
      return;
    }
  // move to the right position in file
  file.seekg(StartIndex);
  file.read((char*)read_data,Length);
  file.close();
  num_samples_in_block = Length/bytes_per_sample;
  beg_index_loaded_block=StartIndex;
  end_index_loaded_block=StartIndex+Length;
}

void read_data_file::load_block(short * DataNotMember, long int StartIndex, int Length)
{
  // try to open the file
  ifstream file;
  file.open(file_name.c_str(), std::ios::in | std::ios::binary);
  if (file.fail())
    {
      cerr << "Unable to open " << file_name << '\n';
      return;
    }	
  if (bytes_per_sample <=0)
    {
      cerr 	<< "bytes_per_sample <= 0" << '\n';	
      cerr 	<< "read_data_file.load_block(...)" << '\n';
      return;
    }
  
  if (file_size %  bytes_per_sample != 0)
    {
      cerr 	<< "The size of the file can't be divided by "
		<< bytes_per_sample << '\n';
      cerr << "void read_data_file::load_block(long int StartIndex, int Length)" << '\n';
      return;
    }
  
  if (file_size > max_file_size_bytes)
    {
      cerr 	<< "The file is too big" << '\n';
      cerr	<< "max_file_length: " << max_file_size_bytes << '\n';
      cerr << "void read_data_file::load_block(long int StartIndex, int Length)" << '\n';
      return;
    }
  
  if (num_channels <= 0)
    {
      cerr << "num_channels <=0" << '\n';
      cerr << "read_data_file.load_blokd(...)" << '\n';
      return;
    }
  
  if (bytes_per_data_point <= 0)
    {
      cerr << "bytes_per_data_point <= 0" << '\n';
      cerr << "read_data_file.load_block(...)" <<'\n';
      return;
    }
  // move to the right position in file
  file.seekg(StartIndex);
  file.read((char*)DataNotMember,Length);
  file.close();
  num_samples_in_block = Length/bytes_per_sample;
  beg_index_loaded_block=StartIndex;
  end_index_loaded_block=StartIndex+Length;
}



void read_data_file::print_file_parameters()
{
  cout << "file name:" << file_name << '\n';
  cout << "file extention:" << file_extention << '\n';
  cout << "sampling rate:" << sampling_rate << '\n';
  cout << "number of channels:" << num_channels << '\n';
  cout << "bytes per data point:" << bytes_per_data_point << '\n';
  cout << "bytes per sample:" << bytes_per_sample << '\n';
  cout << "file size:" << file_size << '\n';
  cout << "num data in file:" << num_data_in_file << '\n';
  cout << "number of samples in file:" << num_samples_in_file << '\n';
  cout << "length of file:" << (double)num_samples_in_file/sampling_rate << "sec \n";
}
void read_data_file::print_block_parameters()
{
  cout << "number of blocks in file:" << num_blocks << '\n';
  cout << "max block size in bytes:" << max_block_size_bytes << '\n';
  cout << "block size:" << block_size << '\n';
  cout << "remaining block size:" << remaining_block_size <<'\n';
  cout << "number_samples in block:" << num_samples_in_block <<'\n';

  cout << "number of samples in complete block:" << num_samples_in_complete_block << '\n';
  cout << "number of data point in block:" << num_data_in_block <<'\n';
}
int read_data_file::get_num_samples_in_file()
{
  return (int)num_samples_in_file;
}
long read_data_file::get_file_size()
{
  return file_size;
}

void read_data_file::put_channel_in_block      (int ChannelNo, short int* one_channel)
{
  for (int i = 0; i < num_samples_in_block; i++)
    {
      read_data[(i*num_channels)+(ChannelNo)]=one_channel[i];
    }
}
void read_data_file::extract_channel_from_block(int ChannelNo, short int* one_channel)
{
  for (int i = 0; i < num_samples_in_block; i++)
    {
      one_channel[i]=read_data[(i*num_channels)+(ChannelNo)];
    }
}


void read_data_file::get_data_one_channel(int ChannelNo,short* Data, int Size)
{
  // Size is the number of samples to get
  int num_complete_block;
  int num_block_to_load;
  int sample_in_last;
  long int start_index;
  int length; // that should be in bytes
  int index; // that should be in bytes
  // check if Size is not longer than the number of sample in file

  if (Size > (int)num_samples_in_file)
    {
      cerr << "number of samples needed is larger than number of samples in file"
	   << '\n';
      cerr << "read_data_file.get_data_one_channel(int,short*,int)" << '\n';
      return;
    }

  if (ChannelNo < 0 || ChannelNo >= num_channels)
    {
      cerr << "the channel no should be from 0 to " << num_channels-1 << '\n';
      cerr << "read_data_file.get_data_one_channel(int,short*,int)" << '\n';
      return;
    }

 
  // check how many complete blocks will need to be loaded
  num_complete_block = Size/num_samples_in_complete_block;
  // check how many samples to copy in the last block
  
  sample_in_last=Size%num_samples_in_complete_block;
  if(sample_in_last>0)
    { num_block_to_load = num_complete_block+1; }
  else
    { num_block_to_load = num_complete_block; }

  index=0;
  for (int bl = 0; bl < num_block_to_load; bl++)
    {
      // if the block is complete
      if (bl < num_complete_block)
	{
	  start_index=block_size*bl;
	  length=block_size;
	  load_block(start_index,length);
	}        
      // if the block is the last and incomplete block
      if(bl >= num_complete_block)
	{
	  start_index=block_size*bl;
	  length=sample_in_last*bytes_per_sample;
	  load_block(start_index,length);
	}
      for (int i = 0; i < num_samples_in_block; i++)
	{
	  Data[index]=read_data[(i*num_channels)+(ChannelNo)]; /// ChannelNo
	  index++;
	}
    }
}

void read_data_file::get_data_all_channels(short* DataNotMember,int StartIndex, int EndIndex)
{
  // Data = place to store the data from all channel
  // StartIndex = first sample to get
  // EndIndex = last sample to get
  int Size; // number of samples needed
  int num_complete_block;
  int num_block_to_load;
  int sample_in_last;
  long int start_index; // should be in bytes
  int length; // that should be in bytes
  int index; // that should be in bytes
 

  if (StartIndex > (int)num_samples_in_file)
    {cerr << "read_data_file::get_data_all_channels(...) with " 
	  << file_name << "\n"
	  << "StartIndex > num_samples_in_file\n"
	  << "StartIndex " << StartIndex 
	  << " num_samples_in_file " << num_samples_in_file << '\n';
      return ;
    }    
  if (EndIndex > (int) num_samples_in_file)
    {
      cerr << "read_data_file::get_data_all_channels(...) with "
	   << file_name << "\n"
	   << "EndIndex > num_smaples_in_file\n"
	   << "EndIndex " << EndIndex 
	   << " num_samples_in_file " << num_samples_in_file << '\n';
      return;
    }
	
  if  (StartIndex < 0)
    {
      cerr << "read_data_file::get_data_all_channels(...) with "
	   << file_name << "\n"
	   << "StartIndex < 0\n"
	   << "StartIndex " << StartIndex << '\n';
    }
  if (StartIndex>=EndIndex)
    {
      cerr  << "read_data_file::get_data_all_channels(...) with "
	    << file_name << "\n"
	    << "StartIndex >= EndIndex\n"
	    << "StartIndex " << StartIndex 
	    << " EndIndex " << EndIndex << '\n';
    }


  Size=EndIndex - StartIndex;
  // check how many complete blocks will need to be loaded
  num_complete_block = Size/num_samples_in_complete_block;
  // check how many samples to copy in the last block
  
  sample_in_last=Size%num_samples_in_complete_block;
  if(sample_in_last>0)
    { num_block_to_load = num_complete_block+1; }
  else
    { num_block_to_load = num_complete_block; }
  index=0;
  for (int bl = 0; bl < num_block_to_load; bl++)
    {
      
      // if the block is complete
      if (bl < num_complete_block)
	{
	  start_index=(StartIndex*bytes_per_sample)+(block_size*bl);
	  length=block_size;
	  load_block(start_index,length);



	}        
      // if the block is the last and incomplete block
      if(bl >= num_complete_block)
	{
	  start_index=(StartIndex*bytes_per_sample)+(block_size*bl);
	  length=sample_in_last*bytes_per_sample;
	  load_block(DataNotMember,start_index,length); // arguments are in bytes
	}
    }
}

void read_data_file::get_data_one_channel(int ChannelNo, short* Data, int StartIndex, int EndIndex)
{
  // ChannelNo = from 0 to num_channels
  // Data = place to store the data from a channel
  // StartIndex = first sample to get
  // EndIndex = last sample to get
  int Size; // number of samples needed
  int num_complete_block;
  int num_block_to_load;
  int sample_in_last;
  long int start_index; // should be in bytes
  int length; // that should be in bytes
  int index; // that should be in bytes
  // check if Size is not longer than the number of sample in file

  if (StartIndex > (int)num_samples_in_file)
    {cerr << "read_data_file::get_data_one_channel(...) with " 
	  << file_name << "\n"
	  << "StartIndex > num_samples_in_file\n"
	  << "StartIndex " << StartIndex 
	  << " num_samples_in_file " << num_samples_in_file << '\n';
      return ;
    }    
  if (EndIndex > (int) num_samples_in_file)
    {
      cerr << "read_data_file::get_data_one_channel(...) with "
	   << file_name << "\n"
	   << "EndIndex > num_smaples_in_file\n"
	   << "EndIndex " << EndIndex 
	   << " num_samples_in_file " << num_samples_in_file << '\n';
      return;
    }
	
  if  (StartIndex < 0)
    {
      cerr << "read_data_file::get_data_one_channel(...) with "
	   << file_name << "\n"
	   << "StartIndex < 0\n"
	   << "StartIndex " << StartIndex << '\n';
      return;
    }
  if (StartIndex>EndIndex)
    {
      cerr  << "read_data_file::get_data_one_channel(...) with "
	    << file_name << "\n"
	    << "StartIndex > EndIndex\n"
	    << "StartIndex " << StartIndex 
	    << " EndIndex " << EndIndex << '\n';
      return;
    }
  
  if (ChannelNo < 0 || ChannelNo >= num_channels)
    {
      cerr << "read_data_file::get_data_one_channel(...) with "
	   << file_name << "\n"
	   << "ChannelNo should be from 0 to " << num_channels-1 << '\n'
	   << "ChannelNo " << ChannelNo << '\n';
      return;
    }
  
  if (StartIndex==EndIndex)
    {
      return;
    }


  Size=EndIndex - StartIndex;
  // check how many complete blocks will need to be loaded
  num_complete_block = Size/num_samples_in_complete_block;
  // check how many samples to copy in the last block
  
  sample_in_last=Size%num_samples_in_complete_block;
  if(sample_in_last>0)
    { num_block_to_load = num_complete_block+1; }
  else
    { num_block_to_load = num_complete_block; }
  /*
  cout << "Number of samples needed:" << Size << '\n';
  cout << "Samples per block:" << num_samples_in_complete_block << '\n';
  cout << "Number of complete block:" << num_complete_block << '\n';
  cout << "Number of sample in last:" << sample_in_last << '\n';
  cout << "Number of block to load:" << num_block_to_load << '\n';
  */
  index=0;
  for (int bl = 0; bl < num_block_to_load; bl++)
    {

      // if the block is complete
      if (bl < num_complete_block)
	{
	  start_index=(StartIndex*bytes_per_sample)+(block_size*bl);
	  length=block_size;
	  load_block(start_index,length);
	}        
      // if the block is the last and incomplete block
      if(bl >= num_complete_block)
	{
	  start_index=(StartIndex*bytes_per_sample)+(block_size*bl);
	  length=sample_in_last*bytes_per_sample;
	  load_block(start_index,length);
	}
      
      for (int i = 0; i < num_samples_in_block; i++)
	{
	  Data[index]=read_data[(i*num_channels)+(ChannelNo)];
	  index++;
	    	  
	}
    }
}

int read_data_file::get_sampling_rate()
{
  return sampling_rate;
}
int  read_data_file::get_file_is_ok()
{
  return  file_is_ok;
}
void read_data_file::save_shorter_recording_file(int num_samples_new_file, string filename)
{
    // function to print a differential recording file from a normal dat file

  output_file_name = filename;
  int num_complete_block;
  int num_block_to_load;
  int sample_in_last;
  int Size; // number of samples to do
  int length; // that should be in bytes
  
  // open the output file
  //ofstream ofile;
  ofile.open(output_file_name.c_str(), std::ios::out | std::ios::binary);
  if (ofile.fail())
    {
      cerr << "Unable to open " << output_file_name << '\n';
      cerr << "read_data_file::save_differential_recording_file(int, string)\n";
      return;
    }
  
  
  if (num_samples_new_file <= 0 || num_samples_new_file >= num_samples_in_file)
    {
      cerr << "the num_samples_new_file is <= 0 or > than num_samples_in_file(" << num_channels-1 << ")\n";
      cerr << "read_data_file.save_shorter_recording_file(int,string)" << '\n';
      ofile.close();
      return;
    }
  
  Size=(int)num_samples_new_file; // do the whole file
  // check how many complete blocks will need to be loaded
  num_complete_block = Size/num_samples_in_complete_block;
  // check how many samples to copy in the last block
  sample_in_last=Size%num_samples_in_complete_block;
  if(sample_in_last>0)
    { num_block_to_load = num_complete_block+1; }
  else
    { num_block_to_load = num_complete_block; }

  
  for (int bl = 0; bl < num_block_to_load; bl++)
    {
      // if the block is complete
      if (bl < num_complete_block)
	{
	  start_index=block_size*bl;
	  length=block_size;
	  load_block(start_index,length);
	}        
      // if the block is the last and incomplete block
      if(bl >= num_complete_block)
	{
	  start_index=block_size*bl;
	  length=sample_in_last*bytes_per_sample;
	  load_block(start_index,length);
	}

      // write the data
      ofile.write((char*)read_data,length);
    }
  ofile.close();
}
void read_data_file::save_differential_recording_file(int RefChannelNo, string filename)
{
  // function to print a differential recording file from a normal dat file

  output_file_name = filename;
  int num_complete_block;
  int num_block_to_load;
  int sample_in_last;
  int Size; // number of samples to do
  int length; // that should be in bytes
  
  // open the output file
  //ofstream ofile;
  ofile.open(output_file_name.c_str(), std::ios::out | std::ios::binary);
  if (ofile.fail())
    {
      cerr << "Unable to open " << output_file_name << '\n';
      cerr << "read_data_file::save_differential_recording_file(int, string)\n";
      return;
    }
  
  
  if (RefChannelNo < 0 || RefChannelNo >= num_channels)
    {
      cerr << "the reference channel no should be from 0 to " << num_channels-1 << '\n';
      cerr << "read_data_file.save_differential_recording_file(int,string)" << '\n';
      return;
    }

  Size=(int)num_samples_in_file; // do the whole file
  // check how many complete blocks will need to be loaded
  num_complete_block = Size/num_samples_in_complete_block;
  // check how many samples to copy in the last block
  sample_in_last=Size%num_samples_in_complete_block;
  if(sample_in_last>0)
    { num_block_to_load = num_complete_block+1; }
  else
    { num_block_to_load = num_complete_block; }

  
  for (int bl = 0; bl < num_block_to_load; bl++)
    {
      // if the block is complete
      if (bl < num_complete_block)
	{
	  start_index=block_size*bl;
	  length=block_size;
	  load_block(start_index,length);
	}        
      // if the block is the last and incomplete block
      if(bl >= num_complete_block)
	{
	  start_index=block_size*bl;
	  length=sample_in_last*bytes_per_sample;
	  load_block(start_index,length);
	}

      /// now substract the reference channel from all the channels
      for (int i = 0; i < num_samples_in_block; i++)
	{
	  for (int j = 0; j < num_channels; j++)
	    {
	      if (j != RefChannelNo)
		{
		  read_data[(i*num_channels)+j] = read_data[(i*num_channels)+j] - read_data[(i*num_channels)+RefChannelNo];
		}
	    }

	}

      // print the block to a file
      ofile.write((char*)read_data,length);
    }
  ofile.close();
}

int read_data_from_list_file(read_data_file& file,
			     int num_channels, int channel_no, int sampling_rate, // true for all the files
			     string* file_name, int* file_length, int* file_resofs, int num_files, //information about
			                                                                           // each file
			     short int* data, int start_index, int end_index, // to get the data
			     int last_file_index) // to save time if we read from the same file as the last call.
{
  //  function to read from many data files at the same time
  //  it is assumed that the files are in chronological order
  int file_index_start;
  int start_read;
  int file_index_end;
  int end_read;
  short int* ptr_data;
  int file_index;


  // check that the start and end of reading operation are within the file
  if (start_index<0)
    {
      cerr << "start_index is < than 0\n"
	   << "in read_data_from_list_file\n";
      return 1;
    }
  if (start_index>=end_index)
    {
      cerr << "start_index>= end_index\n"
	   << "in read_data_from_list_file\n";
      return 1;
    }
  if (start_index>file_resofs[num_files-1]+file_length[num_files-1])
    {
      cerr << "start_index is larger then the total file length\n"
	   << "in read_data_from_list_file\n";
      return 1;
    }
  if (end_index>file_resofs[num_files-1]+file_length[num_files-1])
    {
      cerr << "end_index is larger then the total file length\n"
	   << "in read_data_from_list_file\n"
	   << "set to end of files\n";
      end_index=file_resofs[num_files-1]+file_length[num_files-1];
    }

  // find the file index for the start and end of read operation
  for (int i = 0; i < num_files; i++)
    {
      if (start_index>=file_resofs[i] && start_index < file_length[i]+file_resofs[i])
	{
	  file_index_start=i;
	  start_read=start_index-file_resofs[i];
	}
      if(end_index>=file_resofs[i] && end_index < file_length[i]+file_resofs[i])
	{
	  file_index_end=i;
	  end_read=end_index-file_resofs[i];
	}
    }
  // if start and end in the same file as previous read operation, just read more
  if(file_index_start==file_index_end && file_index_start==last_file_index)
    {
      // read
      file.get_data_one_channel(channel_no,data,start_read,end_read);
    }

  // if start and end in the same file but a different one as last time,
  // move the file object to the next file and then read
  if(file_index_start==file_index_end && file_index_start!=last_file_index)
    {
      // go to the right file and then read
      file.set_file_parameters(file_name[file_index_start],num_channels,sampling_rate);
      file.get_data_one_channel(channel_no,data,start_read,end_read);
    }
  // if the start and end of read operation are in different files, 
  // set the file object to the first file, read until the end, go to the next file,
  // if it is not the last read all, when at last file, read until the end read index
  if(file_index_start!=file_index_end)
    {
      // read what can be read in one file, then get what has to be read in the next one
      file.set_file_parameters(file_name[file_index_start],num_channels,sampling_rate);
      file.get_data_one_channel(channel_no,data,start_read,file_length[file_index_start]);
      ptr_data=data+file_length[file_index_start]-start_read; 
      // read from the next file 
      file_index=file_index_start+1;
      while(file_index<file_index_end)
	{ // read the entire file
	  file.set_file_parameters(file_name[file_index],num_channels,sampling_rate);
	  file.get_data_one_channel(channel_no,ptr_data,0,file_length[file_index]);
	  ptr_data=ptr_data+file_length[file_index]; 
	}
      file.set_file_parameters(file_name[file_index_end],num_channels,sampling_rate);
      file.get_data_one_channel(channel_no,ptr_data,0,end_read);
      
    }
  return file_index_end; // return the index of last file.set_file_parameter call
                         // can be passed back to the function to save time next read operation
}
