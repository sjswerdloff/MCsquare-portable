/*
This file is part of the MCsquare software
Copyright © 2016-2017 Université catholique de Louvain (UCL)
All rights reserved.

The MCsquare software has been developed by Kevin Souris from UCL in the context of a collaboration with IBA s.a.
Each use of this software must be attributed to Université catholique de Louvain (UCL, Louvain-la-Neuve). Any other additional authorizations may be asked to LTTO@uclouvain.be.
The MCsquare software is released under the terms of the open-source Apache 2.0 license. Anyone can use or modify the code provided that the Apache 2.0 license conditions are met. See the Apache 2.0 license for more details https://www.apache.org/licenses/LICENSE-2.0
The MCsquare software is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
*/


#include <errno.h>
#include <string.h>
#include <stdio.h>
#include "include/File_process.h"
#include <float.h>
#include <math.h>


int File_exists(const char *FileName){

  FILE *file;
 
  if ((file = fopen(FileName, "r"))){
        fclose(file);
        return 1;
  }

  return 0;
}


int Directory_exists(const char *DirName){
    DIR *directory;
    if((directory = opendir(DirName)) != NULL){
      closedir(directory);
      return 1;
    }
    
    return 0;
}


// A value read from a file, for an error message. "nothing" if there was none.
const char *Shown(const char *token){
  return (token == NULL) ? "nothing" : token;
}


double get_units(char *str){
  if(strcmp(str, "mm") == 0){
      return Umm;
  }
  else if(strcmp(str, "cm") == 0){
      return Ucm;
  }
  else if(strcmp(str, "m") == 0){
      return Um;
  }
  else{
     	printf("\nWarning: Unknown units %s\n", str);
	return 0.0;
  }
}

int isUnsignedInt(char *str){
  if(str == NULL) return 0;

  int i=0;
  int len = strlen(str);

  for (i=0; i<len; i++){
    if (!isdigit(str[i]) && str[i] != 'e' && str[i] != 'E') return 0;
  }

  return 1;
}


int isInt(char *str){
  if(str == NULL) return 0;

  int i=0;
  int len = strlen(str);

  if (str[i] == '-' || str[i] == '+') i++;

  while (i < len) {
    if (!isdigit(str[i]) && str[i] != 'e' && str[i] != 'E') return 0;
    i++;
  }

  return 1;
}


// The letters are checked by the callers. This refuses what they let through: "", ".", "e" and "1e", which atof reads as
// 0 or 1, and numbers too large for a float, such as 1e999, which it reads as infinity (issue #193).
static int is_finite_number(const char *str){
  char *end;
  double value = strtod(str, &end);
  return end != str && *end == '\0' && fabs(value) <= FLT_MAX;
}


int isUnsignedFloat(char *str){
  if(str == NULL || !is_finite_number(str)) return 0;

  int withDecimal=0, withExp=0, i=0;
  int len = strlen(str);

  for (i=0; i<len; i++){
    if (!isdigit(str[i])){
      if (str[i] == '.'){
	if(withDecimal) return 0;
	withDecimal =1;
      }
      else if (str[i] == 'e' || str[i] == 'E'){
	if(withExp) return 0;
	withExp =1;
      }
      else if (str[i] == '-'){
        if(i > 0){
	  if(str[i-1] != 'e' && str[i-1] != 'E') return 0;
	}
	else return 0;
      }
      else if (str[i] == '+'){
        if(i > 0){
	  if(str[i-1] != 'e' && str[i-1] != 'E') return 0;
	}
	else return 0;
      }
      else return 0;
    }
  }

  return 1;
}

int isFloat(char *str){
  if(str == NULL || !is_finite_number(str)) return 0;

  int withDecimal=0, withExp=0, i=0;
  int len = strlen(str);

  for (i=0; i<len; i++){
    if (!isdigit(str[i])){
      if (str[i] == '.'){
        if(withDecimal) return 0;
        withDecimal =1;
      }
      else if (str[i] == '-'){
        if(i > 0){
          if(str[i-1] != 'e' && str[i-1] != 'E') return 0;
        }
      }
      else if (str[i] == 'e' || str[i] == 'E'){
        if(withExp) return 0;
        withExp =1;
      }
      else if (str[i] == '+'){
        if(i > 0){
	        if(str[i-1] != 'e' && str[i-1] != 'E') return 0;
        }
        else return 0;
      }
      else return 0;
    }
  }

  return 1;
}

int isBoolean(char *str){
  if(str == NULL) return 0;

  else if(strcmp(str, "1") == 0 || strcmp(str, "0") == 0) return 1;
  else if(strcmp(str, "true") == 0 || strcmp(str, "false") == 0) return 1;
  else if(strcmp(str, "True") == 0 || strcmp(str, "False") == 0) return 1;
  else if(strcmp(str, "TRUE") == 0 || strcmp(str, "FALSE") == 0) return 1;
  else if(strcmp(str, "yes") == 0 || strcmp(str, "no") == 0) return 1;
  else if(strcmp(str, "Yes") == 0 || strcmp(str, "No") == 0) return 1;
  else if(strcmp(str, "YES") == 0 || strcmp(str, "NO") == 0) return 1;

  else return 0;
}


unsigned int getBoolean(char *str){
  if(str == NULL) return 2;

  else if(strcmp(str, "1") == 0 || strcmp(str, "true") == 0 || strcmp(str, "True") == 0 || strcmp(str, "TRUE") == 0 || strcmp(str, "yes") == 0 || strcmp(str, "Yes") == 0 || strcmp(str, "YES") == 0) return 1;

  else if(strcmp(str, "0") == 0 || strcmp(str, "false") == 0 || strcmp(str, "False") == 0 || strcmp(str, "FALSE") == 0 || strcmp(str, "no") == 0 || strcmp(str, "No") == 0 || strcmp(str, "NO") == 0) return 0;

  else return 2;
}


void CreateDir(char *DirName){

  #if defined(_WIN32)
    _mkdir(DirName);
  #else
    mkdir(DirName, 0755);
  #endif

}


// Output files (issue #223). A file that can't be written, or not to its end, used to crash the run or to leave a short or
// an old file behind with exit code 0. A failure is printed and counted, and the run goes on, because its other files may
// be good. main() then ends with an error: see Check_output_files.
static int Nbr_output_failures = 0;

void Report_output_failure(const char *path, const char *reason){
  printf("\n Error: unable to write \"%s\": %s.\n\n", path, reason);
  #pragma omp atomic
  Nbr_output_failures++;	// beamlets come here in parallel
}


// fopen for a result. Returns NULL if it fails, after reporting it.
FILE *Open_output_file(const char *path, const char *mode){
  FILE *file = fopen(path, mode);
  if(file == NULL) Report_output_failure(path, strerror(errno));
  return file;
}


// fclose for a result. The file remembers any write that failed, so the writes themselves need no check, and what was still
// in its buffer is written here. Returns 0 if everything reached the file, and -1 after reporting it if not. NULL, from an
// Open_output_file that failed, was reported there.
int Close_output_file(FILE *file, const char *path){
  if(file == NULL) return -1;
  int Failed = ferror(file);
  errno = 0;
  if(fclose(file) != 0) Failed = 1;
  if(Failed == 0) return 0;
  Report_output_failure(path, errno != 0 ? strerror(errno) : "not all of it was written");
  return -1;
}


int Count_output_failures(void){
  int Count;
  #pragma omp atomic read
  Count = Nbr_output_failures;
  return Count;
}


// Returns 1, with a last message, if any output file of this run failed.
int Check_output_files(void){
  if(Nbr_output_failures == 0) return 0;
  printf("\n Error: %d output file(s) could not be written (see above). A file with that name is incomplete, or from an earlier run: do not use it.\n\n", Nbr_output_failures);
  return 1;
}


// Appends the file "from" to the open file fd_to. Returns -1 if it can't be read or written. A failed write is reported when
// fd_to is closed. fwrite returns 0 when the disk is full: it was tried again for ever.
int Append_file(FILE *fd_to, const char *from){

  char buf[4096];
  size_t nread;

  FILE *fd_from = fopen(from, "rb");
  if(fd_from == NULL){
    printf("\n Error: unable to open the temporary file \"%s\": %s.\n\n", from, strerror(errno));
    return -1;
  }

  int Failed = 0;
  while(Failed == 0 && (nread = fread(buf, 1, sizeof(buf), fd_from)) > 0){
    if(fwrite(buf, 1, nread, fd_to) != nread) Failed = 1;
  }
  if(ferror(fd_from)){
    printf("\n Error: unable to read the temporary file \"%s\".\n\n", from);
    Failed = 1;
  }
  fclose(fd_from);

  return Failed ? -1 : 0;
}


void str_replace(char *search , char *replace , char *subject){

    char  *p = NULL , *old = NULL , *new_subject = NULL ;
    int c = 0 , search_size;
     
    search_size = strlen(search);
     
    //Count how many occurences
    for(p = strstr(subject , search) ; p != NULL ; p = strstr(p + search_size , search))
    {
        c++;
    }
     
    //Final size
    c = ( strlen(replace) - search_size )*c + strlen(subject);
     
    //New subject with new size
    new_subject = malloc( c );
     
    //Set it to blank
    strcpy(new_subject , "");
     
    //The start position
    old = subject;
     
    for(p = strstr(subject , search) ; p != NULL ; p = strstr(p + search_size , search))
    {
        //move ahead and copy some text from original subject , from a certain position
        strncpy(new_subject + strlen(new_subject) , old , p - old);
         
        //move ahead and copy the replacement text
        strcpy(new_subject + strlen(new_subject) , replace);
         
        //The new start position after this search match
        old = p + search_size;
    }
     
    //Copy the part after the last search match
    strcpy(new_subject + strlen(new_subject) , old);

    //Copy results
    strcpy(subject, new_subject);
     
    //free(new_subject);
}
