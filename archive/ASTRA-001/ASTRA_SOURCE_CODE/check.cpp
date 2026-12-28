#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <set>
#include <vector>
#include <algorithm>
using P=std::array<int,4>;
using E=std::pair<P,int>;
int L;
P step(P x,int d,int n=1){x[d]=(x[d]+n+L)%L;return x;}
int label(const P& x,const std::array<std::set<P>,3>& layers) {
  for(int i=0;i<3;i++) if(layers[i].count(x))return i;
  return 3;
}
void check_grid(int dir){
  P x{},y=step(x,dir);
  std::array<std::set<P>,3> layers;
  layers[0]={x,y};
  for(auto p:layers[0]) for(int i=0;i<4;i++) for(int s:{-1,1}){
    P z=step(p,i,s); if(!layers[0].count(z)) layers[i==dir?1:2].insert(z);
  }
  std::set<P> nodes;
  for(auto a:layers)nodes.insert(a.begin(),a.end());
  assert(nodes.size()==16 && layers[1].size()==2 && layers[2].size()==12);
  int c[4][4]={};
  for(auto p:nodes)for(int j=0;j<4;j++)for(int s:{-1,1}){
    P z=step(p,j,s);
    if(nodes.count(z)&&s<0)continue;
    int a=label(p,layers),b=label(z,layers); if(a>b)std::swap(a,b); ++c[a][b];
  }
  assert(c[0][0]==1 && c[0][1]==2 && c[0][2]==12 && c[0][3]==0);
  assert(!c[1][1] && !c[1][2] && c[2][2]==6);
  // Squared energy multiplied by 72^2. Opposite vectors give the largest cross cost.
  int a=9,b=8;
  int en=c[0][1]*(72-a)*(72-a)+c[0][2]*(72-b)*(72-b)
        +c[2][2]*4*b*b+c[1][3]*a*a+c[2][3]*b*b;
  assert(en*12==149*72*72);
  std::set<E> nbh;
  int rows=0;
  for(int j=0;j<4;j++)if(j!=dir) for(int s:{0,-1}){
    P o=step(x,j,s);
    for(auto e:std::array<E,4>{E{o,dir},E{step(o,j),dir},E{o,j},E{step(o,dir),j}}){
      rows++; if(e!=E{x,dir})nbh.insert(e);
    }
  }
  assert(rows==24 && nbh.size()==18);
  int h[3]={}; for(auto e:nbh){
    int dd=std::abs(2*e.first[3]+(e.second==3)-(dir==3));
    int dz=std::min(dd,2*L-dd); assert(dz<=2); ++h[dz];
  }
  if(dir==3)assert(h[1]==12 && h[2]==0);
  else assert(h[1]==4 && h[2]==2);
}
int main(){
  for(L=5;L<=24;L++)for(int dir=0;dir<4;dir++)check_grid(dir);
  std::cout<<"80 local torus checks passed. Energy <= 149/12.\n";
  assert((149+48)*7152==197*2*149*24);
  // elliptic coefficient pi/(2K(-1)) = AGM(1,sqrt(2))
  long double a=1,b=std::sqrt(2.L);
  for(int i=0;i<9;i++){long double m=(a+b)/2;b=std::sqrt(a*b);a=m;}
  std::cout<<std::setprecision(13)<<"AGM coefficient "<<a<<"\n";
  assert(std::abs(a-1.198140235L)<5e-10L);
  std::cout<<"Threshold "<<197.L/7152<<"\n";
}
