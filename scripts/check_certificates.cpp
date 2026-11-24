// Independent binary-field certificate checker. C++17, no external libraries.
// Input lines: E expected_fields expected_prime expected_composite expected_example expected_equations
//              F n modulus_hex
//              C category n target_t certificate_t c_hex count root_hex ...
// The integer bit at position i is the coefficient of X^i over F_2.
// All arithmetic is exact; no random choices and no floating-point operations.
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using Word = std::uint64_t;
using Poly = std::vector<Word>;

void trim(Poly &a) { while (!a.empty() && a.back() == 0) a.pop_back(); }
int degree(const Poly &a) {
    if (a.empty()) return -1;
    return static_cast<int>(64 * (a.size() - 1)) + 63 - __builtin_clzll(a.back());
}
bool bit(const Poly &a, int i) {
    return i >= 0 && static_cast<std::size_t>(i / 64) < a.size()
        && ((a[i / 64] >> (i % 64)) & 1);
}
Poly from_hex(std::string s) {
    if (s.rfind("0x", 0) == 0 || s.rfind("0X", 0) == 0) s.erase(0, 2);
    if (s.empty()) throw std::runtime_error("Empty polynomial encoding");
    for (char c : s) if (!std::isxdigit(static_cast<unsigned char>(c)))
        throw std::runtime_error("Non-hexadecimal polynomial encoding");
    Poly a;
    while (!s.empty()) {
        std::size_t start = s.size() > 16 ? s.size() - 16 : 0;
        a.push_back(std::stoull(s.substr(start), nullptr, 16));
        s.erase(start);
    }
    trim(a); return a;
}
void add_to(Poly &a, const Poly &b) {
    if (a.size() < b.size()) a.resize(b.size());
    for (std::size_t i = 0; i < b.size(); ++i) a[i] ^= b[i];
    trim(a);
}
void xor_shift(Poly &a, const Poly &b, int shift) {
    if (b.empty()) return;
    std::size_t offset = shift / 64;
    unsigned rem = shift % 64;
    std::size_t need = offset + b.size() + (rem != 0);
    if (a.size() < need) a.resize(need);
    if (rem == 0) {
        for (std::size_t j = 0; j < b.size(); ++j) a[offset+j] ^= b[j];
    } else {
        for (std::size_t j = 0; j < b.size(); ++j) {
            a[offset+j] ^= b[j] << rem;
            a[offset+j+1] ^= b[j] >> (64-rem);
        }
    }
}
Poly remainder(Poly a, const Poly &b) {
    int db = degree(b);
    if (db < 0) throw std::runtime_error("Polynomial division by zero");
    for (int i = degree(a); i >= db; --i) if (bit(a, i)) xor_shift(a, b, i-db);
    trim(a); return a;
}
Poly gcd_poly(Poly a, Poly b) {
    while (!b.empty()) { Poly r = remainder(a,b); a.swap(b); b.swap(r); }
    return a;
}
Word spread(std::uint32_t x) {
    Word z=x;
    z=(z|(z<<16))&0x0000FFFF0000FFFFULL;
    z=(z|(z<<8)) &0x00FF00FF00FF00FFULL;
    z=(z|(z<<4)) &0x0F0F0F0F0F0F0F0FULL;
    z=(z|(z<<2)) &0x3333333333333333ULL;
    z=(z|(z<<1)) &0x5555555555555555ULL;
    return z;
}
Poly square_mod(const Poly &a, const Poly &p) {
    Poly out(a.size()*2);
    for (std::size_t i=0;i<a.size();++i) {
        out[2*i]=spread(static_cast<std::uint32_t>(a[i]));
        out[2*i+1]=spread(static_cast<std::uint32_t>(a[i]>>32));
    }
    trim(out); return remainder(std::move(out),p);
}
Poly multiply_mod(const Poly &a, const Poly &b, const Poly &p) {
    Poly out;
    for (std::size_t i=0;i<a.size();++i) {
        Word w=a[i];
        while (w) {
            unsigned j=__builtin_ctzll(w);
            xor_shift(out,b,static_cast<int>(64*i+j));
            w &= w-1;
        }
    }
    trim(out); return remainder(std::move(out),p);
}
std::set<int> prime_divisors(int n) {
    std::set<int> out;
    for (int p=2;p*p<=n;++p) if (n%p==0) {
        out.insert(p); while(n%p==0)n/=p;
    }
    if(n>1)out.insert(n);
    return out;
}
bool irreducible(const Poly &p,int n) {
    if(degree(p)!=n || !bit(p,0))return false;
    std::set<int> checks;
    for(int l:prime_divisors(n))checks.insert(n/l);
    Poly x{2}, f=x;
    for(int i=1;i<=n;++i) {
        f=square_mod(f,p);
        if(checks.count(i)) {
            Poly diff=f;add_to(diff,x);
            if(gcd_poly(p,diff)!=Poly{1})return false;
        }
    }
    return f==x;
}
bool independent(const std::vector<Poly> &roots) {
    std::map<int,Poly> pivots;
    for(Poly a:roots) {
        while(!a.empty()) {
            int k=degree(a);auto found=pivots.find(k);
            if(found==pivots.end()) {pivots.emplace(k,a);break;}
            add_to(a,found->second);
        }
        if(a.empty())return false;
    }
    return true;
}
Poly inverse_mod(Poly u, const Poly &p) {
    if(u.empty())throw std::runtime_error("Inverse of zero");
    Poly v=p,g1{1},g2;
    while(u!=Poly{1}) {
        if(u.empty())throw std::runtime_error("Inverse of nonunit");
        int shift=degree(u)-degree(v);
        if(shift<0) {u.swap(v);g1.swap(g2);shift=-shift;}
        xor_shift(u,v,shift);trim(u);
        xor_shift(g1,g2,shift);trim(g1);
    }
    return remainder(std::move(g1),p);
}
Poly power_function(const Poly &x,int t,const Poly &p) {
    if(x.empty())return {};
    Poly q=x;
    for(int j=0;j<t;++j)q=square_mod(q,p);
    return multiply_mod(q,inverse_mod(x,p),p);
}
void check_six_derivatives(const std::vector<Poly> &roots,int t,const Poly &p) {
    Poly iz=inverse_mod(roots[0],p),zplus=roots[0];add_to(zplus,Poly{1});
    Poly b=multiply_mod(roots[0],inverse_mod(zplus,p),p);
    std::set<Poly> points;
    for(int mask=2;mask<8;++mask) {
        Poly z;
        for(int i=0;i<3;++i)if(mask&(1<<i))add_to(z,roots[i]);
        Poly x=multiply_mod(z,iz,p);
        if(x.empty() || x==Poly{1} || !points.insert(x).second)
            throw std::runtime_error("Invalid derivative witness points");
        Poly y=x;add_to(y,Poly{1});
        Poly lhs=power_function(x,t,p);add_to(lhs,power_function(y,t,p));
        if(lhs!=b)throw std::runtime_error("Derivative identity failed");
    }
}
int main() {
    try {
        std::map<int,Poly> fields;
        std::set<std::tuple<std::string,int,int>> records;
        std::size_t equations=0,main_records=0;
        std::map<std::string,std::size_t> category_counts;
        std::size_t expected_fields=0,expected_prime=0,expected_composite=0,expected_example=0,expected_equations=0;
        bool have_header=false;
        std::string line;
        while(std::getline(std::cin,line)) {
            if(line.empty() || line[0]=='#')continue;
            std::istringstream ss(line);char kind;ss>>kind;
            if(!ss)throw std::runtime_error("Malformed input line");
            if(kind=='E') {
                if(have_header || !fields.empty() || !records.empty())
                    throw std::runtime_error("Duplicate or misplaced expected-count header");
                ss>>expected_fields>>expected_prime>>expected_composite>>expected_example>>expected_equations;
                if(!ss || !expected_fields || !expected_prime || !expected_composite || !expected_example || !expected_equations)
                    throw std::runtime_error("Invalid expected-count header");
                have_header=true;
            } else if(kind=='F') {
                if(!have_header)throw std::runtime_error("Missing expected-count header");
                int n;std::string ph;ss>>n>>ph;
                if(!ss || n<3 || n%2==0 || fields.count(n))throw std::runtime_error("Invalid or duplicate field");
                Poly p=from_hex(ph);
                if(!irreducible(p,n))throw std::runtime_error("Reducible field modulus at n="+std::to_string(n));
                fields.emplace(n,p);
            } else if(kind=='C') {
                if(!have_header)throw std::runtime_error("Missing expected-count header");
                int n,t,tc,count;std::string category,ch;ss>>category>>n>>t>>tc>>ch>>count;
                if(!ss || count<3 || count>32 || t<2 || t>=n || (tc!=t && tc!=n-t+1))
                    throw std::runtime_error("Invalid certificate header");
                if(category!="prime" && category!="composite" && category!="example")
                    throw std::runtime_error("Unknown certificate category");
                if(!records.emplace(category,n,t).second)throw std::runtime_error("Duplicate certificate key");
                auto found=fields.find(n);if(found==fields.end())throw std::runtime_error("Missing field");
                const Poly &p=found->second;Poly c=from_hex(ch);
                if(c.empty() || degree(c)>=n)throw std::runtime_error("Noncanonical c");
                std::vector<Poly> roots;
                for(int i=0;i<count;++i) {
                    std::string zh;ss>>zh;if(!ss)throw std::runtime_error("Missing root");
                    Poly z=from_hex(zh);
                    if(degree(z)>=n)throw std::runtime_error("Noncanonical root");
                    Poly left=square_mod(z,p);add_to(left,z);
                    Poly right=z;for(int j=0;j<tc;++j)right=square_mod(right,p);
                    right=multiply_mod(c,right,p);
                    if(left!=right)throw std::runtime_error("Bad root at (n,t)=("+std::to_string(n)+","+std::to_string(t)+")");
                    roots.push_back(z);++equations;
                }
                if(!independent(roots))throw std::runtime_error("Dependent roots");
                check_six_derivatives(roots,tc,p);
                ++category_counts[category];
                if(category=="prime" || category=="composite")++main_records;
            } else throw std::runtime_error("Unknown record type");
            std::string extra;if(ss>>extra)throw std::runtime_error("Extra tokens on input line");
        }
        if(!have_header || fields.size()!=expected_fields || category_counts["prime"]!=expected_prime
           || category_counts["composite"]!=expected_composite || category_counts["example"]!=expected_example
           || equations!=expected_equations)
            throw std::runtime_error("Incomplete stream: actual counts do not match the required header");
        std::cout<<"PASS: "<<fields.size()<<" irreducible field moduli; "<<records.size()
                 <<" certificates; "<<equations<<" original root equations; all independent.\n";
        std::cout<<"PASS: six distinct derivative solutions for every certificate; "
                 <<6*records.size()<<" derivative equations in total, including "
                 <<6*main_records<<" for "<<main_records<<" main-classification records.\n";
    } catch(const std::exception &e) {
        std::cerr<<"FAIL: "<<e.what()<<"\n";return 1;
    }
}
