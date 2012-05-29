/***************************************************************
Name: bin_to_txt
Purpose:	get the data from a binary file (of int) and print to the std::cout
              
                the program takes 3 args 1) prog name
                                         2) file name
                                         3) field number
                                         4) num of fields

					 **** the binary data must be int

Output:        the program outputs the data in the standard output


Author: kevin allen
***************************************************************/
#include <iostream>
#include <string>
#include <fstream>
#include <assert.h>
#include <cstdlib>
#include "../../config.h"
#define MAXFILE 100000000
using namespace std;
int main(int argc, char *argv[])
{
  char* prog_name=argv[0];
 if (argc != 4)
   {
     cerr << '\n';
     cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
     cerr << prog_name << " takes 4 arguments\n " << '\n'
	  << prog_name << "  filename field_no num_fields\n" 
	  << "Here is an example : " << prog_name << " jc25-0504_01.trk 2 21\n";
     cerr << '\n';
     return (1);
   }
 string file_name;
int field_no = 0;
int num_fields = 0;
ifstream file;
int file_size = 0;
int num_data = 0;
int sample_size = 0;
int num_samples = 0;
int *data;

 file_name = argv[1];
 sscanf(argv[2],"%d",&field_no);
 sscanf(argv[3],"%d",&num_fields);
 // check that arg make sense
 if (field_no >= num_fields || field_no < 0)
   {
     cerr << "Error: field_no >= num_fields || field_no < 1" << '\n';
     cerr << "binary_to_text" << '\n';
     return 1;
   }
 if (num_fields < 1 || num_fields > 1000 )
   {
     cerr << "Error: num_fields < 1 || num_fields > 1000" << '\n';
     cerr << "binary_to_text" << '\n';
     return 1;
   }

 // try to open the file
 file.open(file_name.c_str(), std::ios::in | std::ios::binary);
 if (file.fail())
   {
     cerr << "Unable to open " << file_name << '\n';
     cerr << "binary_to_text" << '\n';
     return 1;
   }

 // get the size
 file.seekg(0, ios::end);
 file_size = file.tellg();
 file.seekg(0,ios::beg);
	
  // make sure size of file can be divided by (sizeof(int)*num_fields)
 if ( (file_size% (sizeof(int)*num_fields)) != 0)
   {
     cerr << "Error : file_size%(sizeof(int)*num_fields) != 0" << '\n';
     cerr << "binary_to_text" << '\n';
     file.close();
     return 1;
   }
 
 // if size of the file is too big (this prog works with relatively small files
 if (file_size > MAXFILE || file_size < 0 )
   {
     cerr << "Error : file_size > 10000000 || file_size < 0" << '\n';
     cerr << "binary_to_text" << '\n';
     file.close();
     return 0;
   }
 // how many samples in file
 num_data = file_size/sizeof(int);
 sample_size = sizeof(int)*num_fields;
 num_samples =  file_size/(sample_size); 
 // read the file in one shot, it is faster
 data = new int[num_data];
 file.seekg(0);
 file.read((char*)data,file_size);
 file.close();
 // loop and print to standard input
 for (int i = 0; i < num_samples; i++)
   {
     cout << data[i * num_fields + field_no] << '\n';
   }
 delete[] data;
 return(1);
}
