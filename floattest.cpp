
#include"integerb.h"
#include<iostream>
floatb ftest_floatb_type(floatb a)
{
    for(int i=0;i<20;i++)
    {
        a=fsin(a);
        a=a*fb(100);
    }
    return a; 
}
floatb ftest_mpfr_type(floatb a)
{
    for(int i=0;i<20;i++)
    {
        a.setvalidlength(floatb::fblen+2);
        a=fsin(a);
        a.setvalidlength(floatb::fblen);
        a=a*fb(100);
    }
    a.setvalidlength(floatb::fblen);
    return a; 
}
int main()
{
    floatb::fblen=500;
    floatb u=ftest_mpfr_type(fb(1.3));
    floatb::fblen=600;
    floatb v=ftest_floatb_type(fb(1.3));
    std::cout<<mathb::samelimb(u,v)<<" "<<u.validlength()<<" "<<v.validlength();
}
