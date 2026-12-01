#include"integerb.h"
#include<iostream>
int main()
{
    int test=100,k=20;
    floatb::fblen=test+k;
    floatb a=ftan(fb(9.4));
    floatb::fblen=test;
    floatb b=ftan(fb(9.4));
    std::cout<<mathb::samelimb(a,b)<<" "<<b.validlength()<<"\n";
    std::cout<<b.NUM.num[b.LOW]<<" "<<a.NUM.num[a.LOW+k]<<"\n";
    b.print(1,0);
}
