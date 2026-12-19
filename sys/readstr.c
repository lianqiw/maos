/*
  Copyright 2009-2026 Lianqi Wang
  
  This file is part of Multithreaded Adaptive Optics Simulator (MAOS).

  MAOS is free software: you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software
  Foundation, either version 3 of the License, or (at your option) any later
  version.

  MAOS is distributed in the hope that it will be useful, but WITHOUT ANY
  WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
  A PARTICULAR PURPOSE.  See the GNU General Public License for more details.

  You should have received a copy of the GNU General Public License along with
  MAOS.  If not, see <http://www.gnu.org/licenses/>.
*/
#include <ctype.h> /*isspace */
#include <strings.h> //strncasecmp
#include <limits.h>
#include "readstr.h"
#include "misc.h"
#include "bin.h"
#include "scheduler_client.h"
/**
   Group all routines that are used to parse values from string that contain
   key=value pairs.
*/

/**
   Obtain a string array value from the key. String entries must be separated by
   coma [,]. Enclosing with quote is optional, but necessary to protect spaces.
   Examples:
   []: no entry
   [,]: two empty strings
   [a,b]: two strings: "a" and "b";
   [a,b,]: three strings, "a", "b", and ""
   ['a b']: one string "a b".

   @param[in,out] res Result. If len is nonzero and *res is set, it is pre-allocated with len entries; otherwise it is allocated.
   @param[in] len max number of values to read. 0 means no limit.
   @param[in] relax Whether fewer entries are permitted: 0 no, 1 only if a single entry is given, 2 any number. Missing entries are copied from last.
   @param[in] key the key that needs the value.
   @param[in] sdata Input string
   @return Number of entries, including those copied when relax is set.
*/
int readstr_strarr(char*** res, int len, int relax, const char *key, const char *sdata){
	int count=0;
	int maxcount=len;
	if(len&&*res){//pre allocatrd data.
		memset(*res, 0, sizeof(char*)*len);
	} else{
		if(!len) maxcount=5;
		*res=mycalloc(maxcount, char*);
	}
	if(!sdata) return count;
	const char* sdataend=0;//sdata+strlen(sdata);
	const char* sdata2=sdata;
	int err=0;
	sdata2=trim_string(sdata2, &sdataend);
	if(!sdata2){//blank string
		sdata2=sdataend=sdata;
	}else if(sdata2[0]=='['){
		sdata2++;
		sdataend--;
		if(sdataend<sdata2||sdataend[0]!=']'){
			error("%s=%s: unmatched [] in input.\n", key, sdata);
			err=1;
			sdataend=sdata2;//do not parse
		}
	}
	/*skip spaces*/
	while(sdata2<sdataend&&isspace((unsigned char)sdata2[0])){
		sdata2++;
	}
	int end_coma=0;//end with coma. append an additional element.
	while(!err&&(sdata2<sdataend||end_coma)){
		//sdata2 is current value star
		//sdata4 is current value end
		//sdata3 is next value start		
		const char* sdata4=sdataend;
		const char* sdata3;
		end_coma=0;
		//If entry is quoted
		if(sdata2[0]=='"'||sdata2[0]=='\''){
			char sep=sdata2[0];
			sdata2++;
			sdata4=strchr(sdata2, sep);//find matching quote.
			if(!sdata4){
				error("%s=%s: unmatched quote in input\n", key, sdata);
				err=1;
				break;
			}
			sdata3=sdata4+1;
			//Skip spaces
			while(sdata3<sdataend&&isspace((unsigned char)sdata3[0])){
				sdata3++;
			}
			//separator following the quote.
			if(sdata3[0]==','/*||sdata3[0]==';'*/){
				sdata3++;
				end_coma=1;
			}
		} else{
			//Find the next separator
			char sep[]=",";//entries are separated by ,
			for(size_t is=0; is<sizeof(sep); is++){
				const char* tmp=strchr(sdata2, sep[is]);
				if(tmp&&tmp<sdata4&&tmp<sdataend){
					sdata4=tmp;
					break;
				}
			}
			if(sdata4[0]==','/*||sdata4[0]==';'*/){
				end_coma=1;
			}
			//skip the separator
			sdata3=sdata4+1;
		}
		if(count>=maxcount){//check memory
			if(!len){
				maxcount*=2;
				*res=myrealloc(*res, maxcount, char*);
			} else{
				error("%s=%s: need %d numbers, but got more than %d.\n", key, sdata, len, count);
				err=1;
				break;
			}
		}
		if(sdata4>sdata2){/*found non-empty str*/
			sdata2=trim_string(sdata2, &sdata4);
			(*res)[count++]=sdata2?mystrndup(sdata2, sdata4-sdata2):NULL;
		} else{/*found empty str*/
			(*res)[count++]=NULL;
		}
		sdata2=sdata3;
		while(sdata2<sdataend&&(sdata2[0]==' ')){//skip space
			sdata2++;
		}
	}
	if(err){
		//keep the entries that are already read. Do not fill.
	}else if(count && count<len){//not enough entry
		if(!relax||(relax==1&&count>1)){
			error("%s=%s: require %d numbers, but got %d.\n", key, sdata, len, count);
		}else{
			dbg3("%s=%s: Fill %d to %d by value in %d\n", key, sdata, count, len, count-1);
			for(int i=count; i<len; i++){
				(*res)[i]=(*res)[count-1]?strdup((*res)[count-1]):NULL;
			}
			count=len;
		}
	}
	if(!len){
		if(count>0){
			*res=myrealloc(*res, count, char*);
		} else{
			free(*res); *res=NULL;
		}
	}
	return count;
}
/**
   Parse the extra expression to the form _*mul+add. It supports +,-,*,/ operators with no space before the operator.

   @param[out] vmul Multiplicative factor.
   @param[out] vadd Additive term.
   @param[in,out] pendptr Pointer to the start of the expression; updated to the end of the parsed expression.
   @return 0 on success, -1 if an operator is not followed by a number (*pendptr is not updated).
*/
static int parse_expr(double* vmul, double* vadd, char** pendptr){
	*vmul=1;
	*vadd=0;
	if(!pendptr || !*pendptr) {
		dbg("parse_expr: string is empty.\n");
		return 0;
	}
	char *endptr=*pendptr;
	double valpriv=1;
	int optpriv=0;

	while(endptr[0]=='/'||endptr[0]=='*'||endptr[0]=='+'||endptr[0]=='-'){
		char op=endptr[0];
		endptr++;
		while(isspace((unsigned char)endptr[0])) endptr++;
		char *data=endptr;
		double tmp=strtod(data, (char**)&endptr);
		if(data==endptr){
			error("%s: Unable to read a number after operator %c\n", *pendptr, op);
			return -1;
		}
		//convert - to + and / to * for easy handling
		if(op=='-'){
			tmp=-tmp; 
			op='+';
		}else if(op=='/'){
			tmp=1./tmp; 
			op='*';
		}
		//For + operator, commit previous stage if any, stage it and check the next operator
		//For * operator, apply to the stage or the result.
		if(op=='+'){
			if(optpriv){
				*vadd+=valpriv;//add previous val to result
			}
			valpriv=tmp;//record addition for later use
			optpriv=1;
		}else if(op=='*'){
			if(optpriv){//multiply val to previous value and keep it
				valpriv*=tmp;
			}else{//multiply to result
				*vmul*=tmp;
			}
		}
	}
	if(optpriv){
		*vadd+=valpriv;
	}
	*pendptr=endptr;
	return 0;
}

/**
   Read in a number from the value string. Will interpret +,0,*,/ operators if
   there is nospace in between. *endptr0 will be updated to point to the next
   valid entry, or at separator like coma (spaced are skipped).

   @param[in] key the key that needs the value.
   @param[in] data Input string
   @param[out] endptr0 Location in Input string after readed number. May be NULL.
   It is set to the end of the (blank) string if data is empty, and to data if parsing failed.
   @return The number, 0 if data is empty, or NAN if parsing failed.
*/
double readstr_num(const char *key, const char *data, char** endptr0){
	char* endptr;
	if(endptr0) *endptr0=(char*)data;
	while(data && isspace((unsigned char)data[0]) && data[0]!='\0') data++;
	if(!data || data[0]=='\0'){
		warning("%s: cannot parse a number from an empty string. Assume 0.\n", key);
		if(endptr0) *endptr0=(char*)data;
		return 0;
	}
	double res=strtod(data, &endptr);
	if(data==endptr){
		error("%s=%s: unable to parse for a number, assume nan.\n", key, data);
		return NAN;
	}
	double vmul, vadd;
	if(parse_expr(&vmul, &vadd, &endptr)){
		return NAN;
	}
	if(endptr0) *endptr0=endptr;
	return res*vmul+vadd;
}
/**
   Append the number res to the array nfill times.

   @param[in,out] ret The vector for containing the numbers. Reallocated if it is full.
   @param[in] len Total number of elements requested (ret is pre-allocated). 0 means no limit (ret is no pre-allocated)
   @param[in,out] nmax Allocated number of elements in ret; doubled when ret is reallocated.
   @param[in] type The date type of the vector in memory
   @param[in] size The data element size
   @param[in,out] count The existing number of elements in the vector; increased by nfill.
   @param[in] res The number to append
   @param[in] nfill Number of times to append res.
   @return -1 if invalid entry, -2 if more numbers are supplied, 0 if success.
*/
int fill_num(void **ret, int len, int *nmax, int type, int size, int *count, double res, int nfill){
	if(nfill>INT_MAX-*count){
		error("Too many numbers (%d+%d).\n", *count, nfill);
		return -1;
	}
	if(type==M_INT&&!(res>=INT_MIN&&res<=INT_MAX)){//also rejects nan
		error("%g is not a valid integer (int).\n", res);
		return -1;
	}
	if(type==M_LONG&&!(res>=(double)LONG_MIN&&res<(double)LONG_MAX)){
		error("%g is not a valid integer (long).\n", res);
		return -1;
	}
	if(len>0 && *count+nfill>len){
		//warning("Needs %d numbers, but more are supplied.\n", len);
		*count+=nfill;
		return -2;
	}
	for(int i=0; i<nfill; i++){
		if(*count>=*nmax){
			if(*nmax>INT_MAX/2){
				error("Too many numbers (%d).\n", *count);
				return -1;
			}
			*ret=myrealloc(*ret, (size_t)size*(*nmax)*2, char);
			memset((char *)*ret+(size_t)size*(*nmax), 0, (size_t)size*(*nmax));
			*nmax*=2;
		}
		/*assign the value to appropriate array. convert to int if necessary. */
		switch(type){
		case M_INT:
			if(fabs(res-(int)res)>EPS){
				warning("Floating point number supplied while integer is required.\n") ;
			}
			((int *)(*ret))[*count]=(int)res;
			break;
		case M_LONG:
			if(fabs(res-(long)res)>EPS){
				warning("Floating point number supplied while integer is required.\n");
			}
			((long *)(*ret))[*count]=(long)res;
			break;
		case M_DBL:
			((double *)(*ret))[*count]=res;
			break;
		case M_FLT:
			((float *)(*ret))[*count]=(float)res;
			break;
		default:
			error("Invalid type");return -1;
		}
		(*count)++;
	}
	return 0;
}
/**
   Read numerical array from a string. if len is nonzero, *ret should be already allocated.
   NOTICe that continuous numbers are readin as column vector, not row vector(as in matlab)
   Can read in the following formats:
   [1 2 3]   as 3 rows, 1 col [1 2 3] in memory
   [1 2 3]+2 as [3 4 5] in memory
   2*[1 2 3] or [1 2 3]*2 as [2 4 6] in memory
   [1 2 3]/2 as [0.5 1 1.5] in memory
   2/[1 2 3] as [2/1 2/2 2/3] in memory
   2/[1 2 3]*2+1 as [5 3 7/3] in memory

   2-d arrays are groups as column vecotrs (in contrast to matlab that uses rows); semi-colon is used to separate columns.
   [1 2 3; 4 5 6] is 2 d array, 3 rows, 2 columns. In memory is stored as [1 2 3 4 5 6]
   transpose is supported:
   [1 2 3; 4 5 6]' is 2 d array, 2 rows, 3 columns. In memory is stored as [1 4 2 5 3 6]

   when there is no [], only read until there is ';', '\n', or end of str.

   @param[in,out] ret Result. If len is nonzero, it may be pre-allocated with len entries; otherwise it is allocated.
   @param[out] nrow0 Number of rows (nx). May be NULL.
   @param[out] ncol0 Number of columns (ny). May be NULL.
   @param[in] len Max number of values to read. 0 means no limit.
   @param[in] relax Whether fewer entries are permitted: 0 no, 1 only if a single entry is given, 2 any number. Missing entries are copied from last.
   @param[in] type Data type (M_INT, M_LONG, M_DBL, or M_FLT).
   @param[in] key the key that needs the value.
   @param[in] data Input string
   @return Number of values in *ret, including those filled when relax is set, or -1 on error.
*/
int readstr_numarr(void **ret, int *nrow0, int *ncol0, int len, int relax, int type, const char *key, const char *data){
	if(!ret){
		warning("%s=%s: ret is not set\n", key, data);
		return 0;
	}
	int size=0;/*size of each number */

	switch(type){
	case M_INT:
		size=sizeof(int);
		break;
	case M_LONG:
		size=sizeof(long);
		break;
	case M_DBL:
		size=sizeof(double);
		break;
	case M_FLT:
		size=sizeof(float);
		break;
	default:
		error("%s=%s: invalid type", key, data); return -1;
	}
	int nmax=10;
	if(len==0){
		if(!(*ret=calloc(nmax, size))){
			error("%s=%s: failed to allocate memory for ret\n", key, data);return -1;
		}
	} else{
		nmax=len;
		if(*ret){
			memset(*ret, 0, size*len);
		} else{
			*ret=calloc(len, size);
		}
	}
	if(!data||strlen(data)==0){
		return 0;
	}
	const char *startptr=data;
	const char *endptr=0;//temporary pointer
	const char *endarr=0;//indicate end of array parsing
	const char *bopen=0;//bracket open
	const char *bclose=0;//bracket close
	double fact=1;
	double addval=0;
	int power=1;
	int trans=0;
	
	/*process possible numbers before the array. */
	bopen=strchr(startptr, '[');
	const char *sep=strchr(startptr, ';');
	if(sep && bopen && sep<bopen){
		bopen=NULL;//; appears before [, no array.
	}
	if(bopen){/*there is indeed '[' */
		while(startptr[0]!='['){/*parse expression before [. only * and / are allowed*/
			double fact1=strtod(startptr, (char**)&endptr);/*get the number */
			if(startptr==endptr){
				error("%s=%s: invalid entry to parse for numerical array\n", key, data);return -1;
			} else{/*valid number */
				if(power==1){
					fact*=fact1;
				} else{
					fact/=fact1;
				}
				while(isspace((unsigned char)endptr[0])) endptr++;
				if(endptr[0]=='/'){
					power=-1;
				} else if(endptr[0]=='*'){
					power=1;
				} else{
					error("%s=%s: Invalid entry to parse for numerical array.\n", key, data);return -1;
				}
				startptr=endptr+1;
			}
		}
		if(startptr[0]!='['){
			error("%s=%s: Invalid entry to parse for numerical array\n", key, data);return -1;
		}
		startptr++;/*points to the beginning of the array in [] */
		/*process possible numbers after the array. do not use startptr here.*/
	} else{
		/*warning("Expecting array: {%s} should start with [\n", data); */
		endarr=strchr(startptr, ';');
		if(!endarr) endarr=strchr(startptr, '\n');
		if(!endarr) endarr=startptr+strlen(startptr);
	}
	bclose=strchr(startptr, ']');
	if(!bopen && bclose && bclose>endarr){
		bclose=NULL;//] appears after endarr, ignore it.
	}
	if(bclose){/*there is indeed ']'. Handle operations after ] */
		endarr=bclose;
		endptr=bclose+1;
		while(isspace((unsigned char)endptr[0])||endptr[0]=='\''){
			if(endptr[0]=='\'') trans=1-trans;
			endptr++;
		}
		double vmul, vadd;
		if(parse_expr(&vmul, &vadd, (char**)&endptr)){
			return -1;
		}
		addval+=vadd;
		fact*=vmul;
		while(isspace((unsigned char)endptr[0])) endptr++;
		if(!is_end(endptr[0])&&endptr[0]!=';'&&endptr[0]!=','){
			error("%s=%s: There is garbage in the end of the string.\n", key, data);return -1;
		}
	}
	if((bopen!=NULL) != (bclose!=NULL)){
		error("%s=%s: unmatched [] in input.\n", key, data);return -1;
	}
	int count=0;
	int nrow=0;/*number of rows*/
	int ncol=0;/*number of columns*/
	int rowbegin=0;/*beginning of this row*/
	double res=0;
	/*Read in the array between [ and ]*/
	while(startptr<endarr){
		/*parse the string for a floating point number.  */
		res=readstr_num(key, startptr, (char**)&endptr);
		if(startptr==endptr){
			warning("%s=%s: unable to parse a number at %s\n", key, data, startptr);
			break;
		}else startptr=endptr;
		/*apply the factors appear before or after [] */
		if(power==1){
			res=fact*res;
		} else{
			res=fact/res;
		}
		res+=addval;
		
		if(fill_num(ret, len, &nmax, type, size, &count, res, 1)==-1){
			warning("%s=%s: read failed\n", key, data);
			return -1;
		}
		
		if(startptr<endarr){//more data to read
			if(!(isspace((unsigned char)startptr[0])||startptr[0]=='@'|| startptr[0]==';'||startptr[0]==',')){
				error("%s=%s: garbage is found: {%s}\n", key, data, startptr);return -1;
			}
		}
		/*process the number separators. */
		while(startptr<endarr && isspace((unsigned char)startptr[0])) startptr++;//continuous spaces are ignored
		/*if the number is followed by @n, it is repeated n times. */
		if(startptr[0]=='@'){
			startptr++;
			long nrep=strtol(startptr, (char **)&endptr, 10);
			if(nrep>INT_MAX){
				error("%s=%s: @%ld is too large.\n", key, data, nrep); return -1;
			}else if(startptr==endptr){
				nrep=0;
				error("Failed to read an integer after @: %s\n", startptr); return -1;
			} else{
				startptr=endptr;
				if(fill_num(ret, len, &nmax, type, size, &count, res, nrep-1)==-1){
					warning("%s=%s: read failed\n", key, data);
					return -1;
				}
			}
		}
		while(startptr<endarr&&isspace((unsigned char)startptr[0])) startptr++;//continuous spaces are ignored
		if(startptr<endarr && startptr[0]==','){
			startptr++; //a single coma is permitted
		} else if(startptr<endarr && startptr[0]==';'){//; is used to separate into a new row
			ncol++;
			if(nrow==0){
				nrow=count-rowbegin;
			} else if(nrow!=count-rowbegin){
				error("%s=%s: previous row has %d numbers while the current row has %d numbers\n", key, data, nrow, count-rowbegin); return -1;
			}
			rowbegin=count;
			startptr++;
		}
		while(startptr<endarr && isspace((unsigned char)startptr[0])) startptr++;//continuous spaces are ignored
	}
	if(startptr!=endarr){
		error("%s=%s: garbage is found: {%s}\n", key, data, startptr);return -1;
	}
	//postprocessing to satisfy request.
	if(rowbegin<count){/*if last row is not ended with ;*/
		ncol++;
		if(nrow==0){
			nrow=count-rowbegin;
		} else if(nrow!=count-rowbegin){
			error("%s=%s: previous row has %d numbers while the current row has %d numbers\n", key, data, nrow, count-rowbegin); return -1;
		}
	}
	if(nrow*ncol!=count){
		error("%s=%s: nrow=%d, ncol=%d, count=%d\n", key, data, nrow, ncol, count); return -1;
	}
	//count is gauranteed to not exceed len
	if(count>0&&count<len){//not enough values are read
		if(!relax||(relax==1&&count>1)||trans){
			error("%s=%s: require %d numbers, but got %d\n", key, data, len, count);return -1;
		} else{//Fill the array with the last number
			dbg3("%s=%s: fill %d to %d by value in %d\n", key, data, count, len, count-1);
			if(fill_num(ret, len, &nmax, type, size, &count, res, len-count)==-1){
				warning("%s=%s: read failed\n", key, data);
				return -1;
			}
			if(nrow*ncol!=len){//vector
				ncol=1;
				nrow=len;
			}
		}
	}else if(trans&&count>0){
		if(len&&count>len){//only len values are stored in *ret
			error("%s=%s: need %d, but got %d values.\n", key, data, len, count);return -1;
		}
		dbg("%s=%s: transposing %dx%d array\n", key, data, ncol, nrow);
		void* newer=calloc(count, size);
#define DO_TRANS(T)						\
		{							\
			T *from=(T*)(*ret);					\
			T *to=(T*)newer;					\
			for(int icol=0; icol<ncol; icol++){		\
			for(int irow=0; irow<nrow; irow++){		\
				to[icol+ncol*irow]=from[irow+nrow*icol];	\
			}						\
			}							\
		}

		switch(type){
		case M_INT:
			DO_TRANS(int);
			break;
		case M_LONG:
			DO_TRANS(long);
			break;
		case M_DBL:
			DO_TRANS(double);
			break;
		case M_FLT:
			DO_TRANS(float);
			break;
		default:
			error("%s=%s: invalid type", key, data);return -1;
		}
#undef DO_TRANS
		int tmp=ncol; ncol=nrow; nrow=tmp;
		free(*ret);
		*ret=newer;
	} else {
		if(!len){//automatic read
			if(count>0){
				*ret=myrealloc(*ret, size*count, char);
			} else{
				free(*ret);
				*ret=NULL;
			}
		}else{//keep data at zero.
			nrow=len;
			ncol=1;
			if(count>len){
				error("%s=%s: need %d, but got %d values.\n", key, data, len, count);
				count=len;
			}
		}
	}
	if(nrow0) *nrow0=nrow;
	if(ncol0) *ncol0=ncol;
	return count;
}
/**
	Return start of valid region and update pend (if set) to end of valid region. Does not modify the string.
	Leading and trailing spaces and matching quotes are removed.

	@param[in] start Start of the string.
	@param[in,out] pend End of the string (exclusive). Uses the string end if NULL or *pend is NULL. Updated to the end of valid region, or NULL if it is empty.
	@return Start of valid region, or NULL if it is empty. Points into the input string.
*/
const char* trim_string(const char *start, const char **pend){
	if(!start) return NULL;
	const char* end=(pend && *pend)?*pend:(start+strlen(start));
repeat:
	while(start<end && isspace((unsigned char)start[0])) start++;
	while(start<end && isspace((unsigned char)end[-1])) end--;
	if(start>=end){ 
		start=NULL;
		end=NULL;
	} else{
		if(start+1<end && (start[0]=='\''||start[0]=='"')){
			if(end[-1]!=start[0]){
				error("Quote is not matched: {%s}\n", start);
			} else{
				end--;
			}
			start++;
			goto repeat;
		}
	}
	if(pend) *pend=end;
	return start;
}
/**
   Search and return the value correspond to key. Case is ignored; 
   NULL if not found. Do not free the returned pointer. 
   The key must be preceeded by space, semicolon, coma or new line (isspace),
   and succeeded by = sign.

   @param[in] keywords String containing key=value pairs.
   @param[in] key The key.
   @return Pointer to the value in keywords, or NULL if not found.
*/
const char* search_keyword(const char* keywords, const char* key){
	if(!keywords) return NULL;
	const char* ans=NULL;
	//const char* val=header;
	const char* end=NULL;
	keywords=trim_string(keywords, &end);
	if(keywords&&end){
		const long nkey=strlen(key);
		int was_space=1;
		for(const char* p=keywords; p<end; p++){
			const char c=*p;
			if(!isspace((unsigned char)c)&&c!=';'&&c!=','){
				if(was_space){//start of key
					if(!strncasecmp(p, key, nkey)){//match regardless of case.
						p+=nkey;
						while(isspace((unsigned char)*p)&&p<end) p++;
						if(*p=='='){
							p++;
							while(isspace((unsigned char)*p)&&p<end) p++;
							ans=p;
							break;
						} else{
							p--;
						}
					}
				}
				was_space=0;
			} else{
				was_space=1;
			}
		}
	}
	return ans;
}
/**
   Find an entry of keywords (key=value pairs separated by blanks, semicolons,
   or comas) whose key is not in a list, or that is not of the form key=value.

   @param[in] keywords String containing key=value pairs.
   @param[in] allowed Blank separated list of the keys allowed (case is ignored).
   @return Pointer to the first such entry in keywords, or NULL if there is none.
*/
const char* search_keyword_unknown(const char* keywords, const char* allowed){
	const char* end=NULL;
	const char* p=trim_string(keywords, &end);
	if(!p) return NULL;
#define IS_SEP(c) (isspace((unsigned char)(c))||(c)==';'||(c)==',')
	while(p<end){
		while(p<end&&IS_SEP(*p)) p++;
		if(p>=end) break;
		const char* key=p;
		while(p<end&&(isalnum((unsigned char)*p)||*p=='_')) p++;
		const long nkey=p-key;
		while(p<end&&isspace((unsigned char)*p)) p++;
		if(!nkey||p>=end||*p!='='){
			return key;
		}
		p++;
		while(p<end&&isspace((unsigned char)*p)) p++;
		if(p<end&&(*p=='\''||*p=='"')){//quoted value
			const char q=*p++;
			while(p<end&&*p!=q) p++;
			if(p<end) p++;
		}
		while(p<end&&!IS_SEP(*p)) p++;//skip the value
		int found=0;
		for(const char* a=allowed; a&&*a&&!found;){
			while(isspace((unsigned char)*a)) a++;
			const char* a0=a;
			while(*a&&!isspace((unsigned char)*a)) a++;
			found=(a-a0==nkey&&!strncasecmp(a0, key, nkey));
		}
		if(!found){
			return key;
		}
	}
#undef IS_SEP
	return NULL;
}
/**
   Read a number from the header with key

   @param[in] keywords String containing key=value pairs.
   @param[in] key The key.
   @return The number, or NAN if not found.
*/
double search_keyword_num(const char* keywords, const char* key){
	if(!keywords) return NAN;
	const char* val=search_keyword(keywords, key);
	if(val){
		return readstr_num(key, val, NULL);
	} else{
		return NAN;/*not found. */
	}
}
/**
   Read a number from the header and verify. Calls error() if not found or invalid.

   @param[in] keywords String containing key=value pairs.
   @param[in] key The key.
   @return The number.
*/
double search_keyword_num_valid(const char* keywords, const char* key){
	double val=search_keyword_num(keywords, key);
	if(!(val==val)){
		error("{%s}: Unable to parse a number for %s from %s\n", keywords, key, search_keyword(keywords, key));
	}
	return val;
}
/**
   Read a number from the header and use value0 if not found.

   @param[in] keywords String containing key=value pairs.
   @param[in] key The key.
   @param[in] value0 Default value.
   @return The number, or value0 if not found or invalid.
*/

double search_keyword_num_default(const char* keywords, const char* key, double value0){
	double val=search_keyword_num(keywords, key);
	if(!(val==val)){
		val=value0;
	}
	return val;
}
