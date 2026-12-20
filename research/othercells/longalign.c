#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
typedef struct {int score,start,query,same,columns;} cell;
int alignx(const char *ref,const char *seq,int*out){
 int n=strlen(ref),m=strlen(seq);cell best={0};int x=0,y=0;
 cell*row=calloc(m+1,sizeof(cell));
 for(int i=1;i<=n;i++){
  cell last=row[0];
  for(int j=1;j<=m;j++){
   int match=ref[i-1]==seq[j-1];cell t=last;
   if(t.score==0){t.start=i-1;t.query=j-1;}
   t.score+=(match?2:-3);t.same+=match;
   if(row[j].score-3>t.score){t=row[j];t.score-=3;}
   if(row[j-1].score-3>t.score){t=row[j-1];t.score-=3;}
   t.columns++;
   if(t.score<=0)t=(cell){0};
   last=row[j];row[j]=t;
   if(t.score>best.score){best=t;x=i;y=j;}
  }
 }
 free(row);out[0]=best.start;out[1]=x;out[2]=best.query;out[3]=y;out[4]=best.same;out[5]=best.columns;return best.score;
}
