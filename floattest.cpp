#include "integerb.h"
#include <iostream>
#include <vector>
#include <string>
#include <cstdlib>
using namespace std;

enum UFunc { FLN,FEXP,FATAN,FSIN,FCOS,FTAN,ID,MULC,DIVC,ROOT,POW,ADD,SUB,MUL,DIV };
static const char* uname(UFunc f){
    switch(f){case FLN:return "fln";case FEXP:return "fexp";case FATAN:return "fatan";
    case FSIN:return "fsin";case FCOS:return "fcos";case FTAN:return "ftan";
    case ID:return "identity";case MULC:return "mul_const";case DIVC:return "div_const";
    case ROOT:return "root_-147";case POW:return "pow_17";case ADD:return "add";
    case SUB:return "sub";case MUL:return "mul";default:return "div";}
}
static floatb ufunc(UFunc f,const floatb& x){
    switch(f){case FLN:return fln(x);case FEXP:return fexp(x);case FATAN:return fatan(x);
    case FSIN:return fsin(x);case FCOS:return fcos(x);case FTAN:return ftan(x);
    case ID:return x;case MULC:return x*floatb("2.34");case DIVC:return x/floatb("2.34");
    case ROOT:return froot(x,-147);case POW:return fpow(x,17);
    case ADD:return x+floatb("2.34");case SUB:return x-floatb("2.34");
    case MUL:return x*floatb("2.34");default:return x/floatb("2.34");}
}
static bool pass_case(const floatb&a,const floatb&b,int k,int&sam,int&bv,int&gap,long long&ld){
    sam=mathb::samelimb(a,b); bv=b.validlength(); gap=llabs((long long)sam-bv);
    bool has=((int)b.NUM.num.size()>b.LOW+1 && (int)a.NUM.num.size()>a.LOW+k+1);
    ld=has?(long long)b.NUM.num[b.LOW+1]-(long long)a.NUM.num[a.LOW+k+1]:0;
    if(gap<=1)return true;
    if(gap==2 && has && llabs(ld)<=1)return true;
    return false;
}
int main(){
    ios::sync_with_stdio(false); cout.setf(ios::unitbuf);
    const int test=500,k=20;
    vector<string> moderate={
        "0.000000000000000000000000000000000001","0.00012345","0.01","0.1","0.2","0.5","0.9",
        "1.0","1.000000000000000000000000000000000001","1.1","1.25","2.0","2.34e8","2.7",
        "3.141592653589793238462643383279502884","3.45","3.9999","4",
        "4.000000000000000000000000000000000001","4.56","5.7","9.34","9.4","10.5","100.25","12345.6789",
        "1.258886e-9","1.258886e-99"
    };
    vector<string> extreme=moderate;
    extreme.insert(extreme.end(),{"1e9999","1e-9999","1e99999","1e-99999"});
    vector<string> trig=moderate;
    trig.insert(trig.end(),{"1.5707","1.571","3.1415","3.1416","4.7123","6.2831"});
    vector<string> exps=moderate;
    exps.insert(exps.end(),{"1e-9999","1e-999","1e-9","1e-3","1e3","1e6"});
    vector<UFunc> fs={FLN,FEXP,FATAN,FSIN,FCOS,FTAN,ID,MULC,DIVC,ROOT,POW,ADD,SUB,MUL,DIV};

    long long total=0,bad=0,gap2=0,rescued=0;
    for(UFunc f:fs){
        const vector<string>& xs=(f==FEXP||f==FATAN||f==FSIN||f==FCOS||f==FTAN)?moderate:
                                  (f==FLN||f==ROOT||f==POW)?extreme:
                                  (f==ID||f==MULC||f==DIVC)?moderate:extreme;
        for(auto&s:xs){
            floatb::fblen=test+k; floatb a=ufunc(f,floatb(s));
            floatb::fblen=test;   floatb b=ufunc(f,floatb(s));
            int sam,bv,gap; long long ld;
            bool ok=pass_case(a,b,k,sam,bv,gap,ld);
            total++; if(gap==2){gap2++; if(llabs(ld)<=1)rescued++;}
            if(!ok){bad++; cout<<"FAIL\t"<<uname(f)<<'\t'<<s
                <<"\tav="<<a.validlength()<<"\tbv="<<bv<<"\tsam="<<sam
                <<"\tgap="<<gap<<"\tlimb_diff="<<ld<<"\tZ="<<b.ZERO<<'\n';}
        }
    }

    // 指定的指数案例，必须覆盖
    string s="836576663407e-3";
    floatb::fblen=test+k; floatb a=fpow(floatb(s),17);
    floatb::fblen=test;   floatb b=fpow(floatb(s),17);
    int sam=mathb::samelimb(a,b), bv=b.validlength(), gap=bv-sam;
    long long ld1=(long long)b.NUM.num[b.LOW+1]-(long long)a.NUM.num[a.LOW+k+1];
    long long ld0=(long long)b.NUM.num[b.LOW]-(long long)a.NUM.num[a.LOW+k];
    bool special_ok=(sam==498 && bv==500 && gap==2 && llabs(ld1)==1);
    total++; if(gap==2){gap2++; if(llabs(ld1)<=1)rescued++;} if(!special_ok)bad++;
    cout<<"SPECIAL_POW_CASE\t"<<s<<"\tsamelimb="<<sam<<"\tbv="<<bv<<"\tgap="<<gap
        <<"\tlimb1_diff="<<ld1<<"\tlimb0_diff="<<ld0
        <<"\t"<<(special_ok?"PASS":"FAIL")<<'\n';

    // 额外普通二元函数测试
    vector<string> binx={"0.01","0.1","1.0","2.34","3.9999","4","9.34","1e9999","1e-9999"};
    string y="2.34";
    vector<string> bnames={"add","sub","mul","div"};
    for(int op=0;op<4;op++) for(auto&x:binx){
        floatb::fblen=test+k; floatb a;
        floatb::fblen=test;   floatb b;
        if(op==0){floatb::fblen=test+k;a=floatb(x)+floatb(y);floatb::fblen=test;b=floatb(x)+floatb(y);}
        if(op==1){floatb::fblen=test+k;a=floatb(x)-floatb(y);floatb::fblen=test;b=floatb(x)-floatb(y);}
        if(op==2){floatb::fblen=test+k;a=floatb(x)*floatb(y);floatb::fblen=test;b=floatb(x)*floatb(y);}
        if(op==3){floatb::fblen=test+k;a=floatb(x)/floatb(y);floatb::fblen=test;b=floatb(x)/floatb(y);}
        int sam2,bv2,gap2v; long long ld2;
        bool ok=pass_case(a,b,k,sam2,bv2,gap2v,ld2);
        total++; if(gap2v==2){gap2++; if(llabs(ld2)<=1)rescued++;}
        if(!ok){bad++; cout<<"FAIL\t"<<bnames[op]<<'\t'<<x<<'\t'<<y
            <<"\tav="<<a.validlength()<<"\tbv="<<bv2<<"\tsam="<<sam2
            <<"\tgap="<<gap2v<<"\tlimb_diff="<<ld2<<"\tZ="<<b.ZERO<<'\n';}
    }

    cout<<"SUMMARY\ttest="<<test<<"\tk="<<k<<"\ttotal="<<total
        <<"\tbad="<<bad<<"\tgap2="<<gap2<<"\trescued="<<rescued
        <<"\tspecial_pow="<<(special_ok?"PASS":"FAIL")<<'\n';
    return bad?1:0;
}
