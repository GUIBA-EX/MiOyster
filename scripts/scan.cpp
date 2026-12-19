// C++17, substitutions only. Record the union of WC3 and GT2 sensitivity products.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
string rc(string s) {
  reverse(s.begin(),s.end());
  for(char &c:s) switch(c){case 'A':c='T';break;case 'G':c='C';break;case 'C':c='G';break;case 'T':c='A';break;default:c='N';}
  return s;
}
struct Site{int i,w,g;bool end,g_end;};
struct Primer {
  string p;bool reverse;
  // Masks indexed by the sequence letter, mapped to primer orientation.
  unsigned int wc[256]={},gt[256]={},mask,terminal;
  Primer(string a,bool b):p(a),reverse(b){
    if(a.size()>30)throw runtime_error("primer too long");
    mask=(1u<<a.size())-1;terminal=b?7u:7u<<(a.size()-3);
    const map<char,string> allowed={{'A',"A"},{'C',"C"},{'G',"G"},{'T',"T"},{'R',"AG"},{'Y',"CT"},{'S',"CG"},{'W',"AT"},{'K',"GT"},{'M',"AC"},{'B',"CGT"},{'D',"AGT"},{'H',"ACT"},{'V',"ACG"},{'N',"ACGT"}};
    for(int i=0;i<(int)p.size();i++){
      string code=allowed.at(p[i]); unsigned pos=1u<<(b?p.size()-1-i:i);
      for(char c:string("ACGT")){
        char same=b?rc(string(1,c))[0]:c;
        if(code.find(same)!=string::npos)wc[(int)c]|=pos;
        // G:T and T:G in the physical duplex. 'same' is coding-sense at this oligo.
        if((same=='A'&&code.find('G')!=string::npos)||(same=='C'&&code.find('T')!=string::npos))gt[(int)c]|=pos;
      }
    }
    for(int i=0;i<256;i++)gt[i]|=wc[i];
  }
  vector<Site> scan(const string& s)const{
    vector<Site> hits;
    // Parallel bit vectors track all prefix lengths ending here, with error counts capped at 3 or 2.
    unsigned w0=0,w1=0,w2=0,w3=0,g0=0,g1=0,g2=0,last=1u<<(p.size()-1);
    for(int i=0;i<(int)s.size();i++){
      unsigned char c=s[i];unsigned m=wc[c],t=gt[c];
      w3=(((w3<<1)|1)&m)|((w2<<1)|1);w2=(((w2<<1)|1)&m)|((w1<<1)|1);
      w1=(((w1<<1)|1)&m)|((w0<<1)|1);w0=((w0<<1)|1)&m;
      g2=(((g2<<1)|1)&t)|((g1<<1)|1);g1=(((g1<<1)|1)&t)|((g0<<1)|1);g0=((g0<<1)|1)&t;
      if(!((w3|g2)&last))continue;
      int h=i+1-(int)p.size();unsigned wm=0,gm=0;
      for(int j=0;j<(int)p.size();j++){unsigned char x=s[h+j];wm|=wc[x]&(1u<<j);gm|=gt[x]&(1u<<j);}
      hits.push_back({h,__builtin_popcount(mask^wm),__builtin_popcount(mask^gm),(wm&terminal)==terminal,(gm&terminal)==terminal});
    }
    return hits;
  }
  string diff(const string& templ) const {
    string q;
    for(int i=0;i<(int)p.size();i++)if(!(wc[(int)templ[i]]&(1u<<i))){
      int j=reverse?p.size()-1-i:i;
      string base=templ.substr(i,1);
      q+=to_string(j+1)+p[j]+">"+(reverse?rc(base):base)+",";
    }
    if(!q.empty())q.pop_back();
    return q;
  }
};
struct Assay{string name;int f,r;};
int main(){
  ifstream tests("sequences/assays.tsv"),panel("data/panel.tsv");if(!tests||!panel)return 1;
  string line,a,x,y;getline(tests,line);getline(panel,line);vector<Assay> assays;vector<Primer> primers;
  auto index=[&](const string&p,bool r){for(int i=0;i<(int)primers.size();i++)if(primers[i].p==p&&primers[i].reverse==r)return i;primers.emplace_back(p,r);return int(primers.size()-1);};
  while(getline(tests,line)){istringstream fs(line); if(fs>>a>>x>>y)assays.push_back({a,index(x,false),index(y,true)});}
  cout<<"assay\taccession\tstrand\tf5\tf3\tr5\tr3\tlength\tinsert\texact\twc1\twc2\tgt2\twc2_free\twc3_free\tgt2_free\tF_template\tR_template\tF_mismatch\tR_mismatch\tF_differences\tR_differences\n";
  int circ;
  while(panel>>a>>x>>circ){
    int n=x.size();if(n<70)continue;
    for(int rev=0;rev<=1;rev++){
      string s=rev?rc(x):x;if(circ)s+=s.substr(0,min(n,450)-1);
      vector<vector<Site>> hits;
      for(const auto& z:primers)hits.push_back(z.scan(s));
      auto pos=[=](int i){return rev?n-i%n:1+i%n;};
      for(const auto &b:assays){
        const auto& f=primers[b.f];const auto& r=primers[b.r];
        int nf=f.p.size(),nr=r.p.size();
        for(auto l:hits[b.f]){if(l.i>=n)break;
          for(auto h:hits[b.r]){
            int len=h.i+nr-l.i;
            if(len>min(450,n))break;
            if(len<70||len<nf+nr)continue;
            int w=max(l.w,h.w),g=max(l.g,h.g);
            if(w>3&&g>2)continue;
            bool t=l.end&&h.end;string region=s.substr(l.i,len);
            if(region.find_first_not_of("ACGT")!=string::npos)continue;
            auto u=region.substr(0,nf),v=region.substr(len-nr);
            cout<<b.name<<'\t'<<a<<'\t'<<(rev?"-":"+")<<'\t'<<pos(l.i)<<'\t'<<pos(l.i+nf-1)<<'\t'<<pos(h.i+nr-1)<<'\t'<<pos(h.i)<<'\t'<<len<<'\t'<<region.substr(nf,len-nr-nf)<<'\t'<<(w==0)<<'\t'<<(w<=1&&t)<<'\t'<<(w<=2&&t)<<'\t'<<(g<=2&&l.g_end&&h.g_end)<<'\t'<<(w<=2)<<'\t'<<(w<=3)<<'\t'<<(g<=2)<<'\t'<<u<<'\t'<<rc(v)<<'\t'<<l.w<<'\t'<<h.w<<'\t'<<f.diff(u)<<'\t'<<r.diff(v)<<'\n';
          }
        }
      }
    }
  }
}
