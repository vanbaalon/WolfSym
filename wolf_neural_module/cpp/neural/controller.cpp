#include "neural/controller.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <iomanip>
#include <stdexcept>
namespace wolfsymb::neural {
namespace {
struct Local {
    std::array<float,96> f{};
    std::array<double,72> numeric{};
    ExpressionSet symbols;
    long leaves=1, depth=0, numbers=0, negative=0;
};
int digit(char c) { return c<='9'?c-'0':c-'a'+10; }
long bits(const std::string& hex) {
    auto first=hex.front()=='-'?1u:0u;
    int d=digit(hex[first]),b=0;while(d) { ++b;d>>=1; }
    return hex=="0"?0:long(4*(hex.size()-first-1)+b);
}
float residue(const std::string& hex,int p) {
    bool negative=hex.front()=='-';int r=0;
    for(size_t i=negative;i<hex.size();++i) r=(16*r+digit(hex[i]))%p;
    if(negative && r) r=p-r;
    return float(double(r)/p);
}
Local describe(const Expression& e,const ExpressionMap<Local>& memo) {
    Local x;auto children=KernelBridge::args(e);int kind=KernelBridge::node_kind(e);
    x.f[kind]=1; x.leaves=children.empty()?1:1;
    for(const auto& c:children) {
        const auto& v=memo.at(c);x.symbols.insert(v.symbols.begin(),v.symbols.end());
        x.leaves+=v.leaves;x.depth=std::max(x.depth,v.depth+1);x.numbers+=v.numbers;x.negative+=v.negative;
        for(size_t i=0;i<72;++i)x.numeric[i]+=v.numeric[i];
    }
    if(kind==1)x.symbols.insert(e);
    if(kind==0) {
        auto [n,d]=KernelBridge::rational_hex(e);auto bn=bits(n),bd=bits(d);
        if(std::max(bn,bd)>128)throw std::length_error("arithmetic encoder supports at most 128-bit rational parts");
        bool neg=n.front()=='-';size_t begin=neg?1:0;
        for(size_t i=begin;i<n.size();++i)x.numeric[n.size()-1-i]=double(digit(n[i]))/15;
        for(size_t i=0;i<d.size();++i)x.numeric[32+d.size()-1-i]=double(digit(d[i]))/15;
        int primes[]={7,11,13,17};
        for(int i=0;i<4;++i){x.numeric[64+i]=residue(n,primes[i]);x.numeric[68+i]=residue(d,primes[i]);}
        x.numbers=1;x.leaves=d=="1"?1:3;x.f[12]=n=="0"?0:neg?-1:1;
        x.f[13]=std::log1p(bn);x.f[14]=std::log1p(bd);
    }
    if(kind==4){auto exponent=KernelBridge::power(e);x.f[10]=std::tanh(double(exponent)/8);x.f[11]=exponent<0;x.negative+=exponent<0;}
    x.f[5]=std::log1p(children.size());x.f[6]=std::log1p(x.leaves);x.f[7]=double(x.depth)/16;x.f[8]=std::log1p(x.symbols.size());
    long occurrences=0;for(const auto& c:children)occurrences+=memo.at(c).symbols.size();
    x.f[9]=std::log1p(occurrences);x.f[15]=std::log1p(x.numbers);
    for(size_t i=0;i<72;++i)x.f[16+i]=x.numeric[i]/std::max(1L,x.numbers);
    std::vector<Expression> variables(x.symbols.begin(),x.symbols.end());size_t v=variables.size();
    if(v>32)throw std::length_error("arithmetic encoder variable bound");
    std::vector<std::vector<int>> matrix(v,std::vector<int>(v));
    auto terms=kind==2?children:std::vector<Expression>{e};long total=0;
    for(const auto& term:terms){const auto& syms=term==e?x.symbols:memo.at(term).symbols;total+=syms.size();
        for(size_t i=0;i<v;++i)if(syms.count(variables[i]))for(size_t j=0;j<v;++j)if(i!=j && syms.count(variables[j]))++matrix[i][j];}
    long edge=0,tri=0,maximum=0,square=0;
    for(size_t i=0;i<v;++i){long deg=0;for(size_t j=0;j<v;++j){edge+=matrix[i][j];deg+=matrix[i][j]>0;
        for(size_t k=0;k<v;++k)if(i<j && j<k && matrix[i][j] && matrix[j][k] && matrix[k][i])++tri;}
        maximum=std::max(maximum,deg);square+=deg*deg;}
    double relation[]={double(v),double(edge)/2,double(tri),double(maximum),double(square),double(x.negative),double(total),double(x.numbers)};
    for(size_t i=0;i<8;++i)x.f[88+i]=std::log1p(relation[i]);return x;
}
}
namespace {
std::string quote(const std::string& s) {
    std::ostringstream out;out<<'"';for(unsigned char c:s){
        if(c=='"' || c=='\\')out<<'\\'<<c;
        else if(c<32)out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c);
        else out<<c;
    }out<<'"';return out.str();
}
std::string base64(const std::string& data) {
    const char* alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";std::string s;
    for(size_t i=0;i<data.size();i+=3){unsigned a=static_cast<unsigned char>(data[i]),b=i+1<data.size()?static_cast<unsigned char>(data[i+1]):0,c=i+2<data.size()?static_cast<unsigned char>(data[i+2]):0;
        s+=alphabet[a>>2];s+=alphabet[((a&3)<<4)|(b>>4)];s+=i+1<data.size()?alphabet[((b&15)<<2)|(c>>6)]:'=';s+=i+2<data.size()?alphabet[c&63]:'=';
    }return s;
}
}
std::string controller_action_id(const NativeAction& a,const Expression& initial,const Limits& limits) {
    auto source=KernelBridge::digest(a.source),target=KernelBridge::digest(a.target);
    const std::string schema="\"schema\":\"wolfsymb-neural/experimental-1\"";
    if(limits.catalogue=="v1")return sha256_hex("{\"operation\":"+quote(a.operation)+","+schema+",\"source\":"+quote(source)+",\"target\":"+quote(target)+",\"version\":\"rational-macros/1\"}");
    std::map<std::string,std::string> guards;Session walk(0);
    for(const auto& expr:{initial,a.source}){ auto snapshot=walk.snapshot(expr,limits);for(const auto& node:snapshot->nodes)if(KernelBridge::node_kind(node)==4 && KernelBridge::power(node)<0){
        auto base=KernelBridge::args(node)[0];if(KernelBridge::node_kind(base)==0)continue;auto id=KernelBridge::digest(base);
        guards[id]="{\"digest\":"+quote(id)+",\"expression\":"+quote(KernelBridge::surface(base))+",\"expression_cbor\":"+quote(base64(KernelBridge::cbor(base)))+",\"kind\":\"nonzero\"}";
    }
    }
    std::string domain="[";bool first=true;for(const auto& [id,json]:guards){if(!first)domain+=",";first=false;domain+=json;}domain+="]";
    std::string subset="[";for(size_t i=0;i<a.subset.size();++i){if(i)subset+=",";subset+=std::to_string(a.subset[i]);}subset+="]";
    std::string args="{\"coeff_op\":"+quote(a.coeff_op)+",\"inner_op\":"+quote(a.inner_op)+",\"subset\":"+subset+",\"variable\":"+quote(a.variable?KernelBridge::digest(a.variable):"")+"}";
    return sha256_hex("{\"arguments\":"+args+",\"domain_digest\":"+quote(sha256_hex(domain))+",\"operation\":"+quote(a.operation)+","+schema+",\"source\":"+quote(source)+",\"target\":"+quote(target)+",\"version\":\"rational-macros/2.1\"}");
}
void Controller::validate() const {
    if(width>64 || (width && width<1))throw std::invalid_argument("controller width bound");
    size_t h=width?width:3;
    if(input.size()!=controller_dimension*h || bias.size()!=h || (width?(output.size()!=width*3 || output_bias.size()!=3):(!output.empty() || !output_bias.empty())))
        throw std::invalid_argument("controller tensor shape mismatch");
    for(const auto* data:{&input,&bias,&output,&output_bias})for(float x:*data)if(!std::isfinite(x))throw std::invalid_argument("non-finite controller weights");
}
std::array<float,3> Controller::predict(const ControllerFeatures& f) const {
    size_t h=width?width:3;std::vector<float> hidden=bias;
    for(size_t i=0;i<controller_dimension;++i)for(size_t j=0;j<h;++j)hidden[j]+=f[i]*input[i*h+j];
    std::array<float,3> result{};
    if(width){for(auto& x:hidden)x=std::tanh(x);for(size_t j=0;j<3;++j){result[j]=output_bias[j];for(size_t i=0;i<h;++i)result[j]+=hidden[i]*output[i*3+j];}}
    else std::copy(hidden.begin(),hidden.end(),result.begin());
    for(float x:result)if(!std::isfinite(x))throw std::runtime_error("non-finite controller scores");return result;
}
std::vector<ControllerFeatures> controller_features(const Expression& e,const std::vector<NativeAction>& actions,const Limits& b,const std::string& measure,const std::string& form) {
    Session walk(0);auto state=walk.snapshot(e,b);ExpressionMap<Local> memo;
    for(const auto& node:state->nodes)memo.emplace(node,describe(node,memo));
    const std::vector<std::string> ops={"factor","cancel","together","expand","factor_content","merge_terms","num","den","collect","apart"};
    const std::vector<std::string> inner={"","factor","cancel","together","expand","factor_content"},coeff={"","factor","together"};
    std::vector<ControllerFeatures> out;out.reserve(actions.size());
    for(const auto& a:actions){
        if(a.source!=e || !memo.count(a.target))throw std::invalid_argument("stale controller candidate");
        ControllerFeatures f{};std::copy(memo.at(e).f.begin(),memo.at(e).f.end(),f.begin());
        std::copy(memo.at(a.target).f.begin(),memo.at(a.target).f.end(),f.begin()+96);
        auto terms=KernelBridge::args(a.target);ExpressionSet selected,other;
        size_t n=a.subset.size(),m=n?terms.size()-n:0;
        if(n && !KernelBridge::sum(a.target))throw std::invalid_argument("stale subset");
        for(int i:a.subset)if(i<0 || size_t(i)>=terms.size())throw std::invalid_argument("stale subset");
        if(n)for(size_t i=0;i<terms.size();++i){bool yes=std::find(a.subset.begin(),a.subset.end(),int(i))!=a.subset.end();const auto& local=memo.at(terms[i]);
            (yes?selected:other).insert(local.symbols.begin(),local.symbols.end());
            for(size_t j=0;j<96;++j)f[(yes?192:288)+j]+=double(local.f[j])/(yes?n:m);}
        auto position=[](const std::vector<std::string>& list,const std::string& value){auto it=std::find(list.begin(),list.end(),value);if(it==list.end())throw std::invalid_argument("unsupported controller action");return it-list.begin();};
        f[384+position(ops,a.operation)]=1;f[394+position(inner,a.inner_op)]=1;f[400+position(coeff,a.coeff_op)]=1;
        long shared=0;for(const auto& s:selected)shared+=other.count(s);
        f[403]=std::log1p(n);f[404]=std::log1p(shared);f[405]=bool(a.variable);
        f[406]=!form.empty();f[407]=measure=="leaf_count";f[408]=measure=="dag_size";f[409]=measure=="term_count";f[410]=measure=="depth";f[411]=1;
        out.push_back(f);
    }return out;
}
}
