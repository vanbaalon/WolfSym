#include "neural/controller.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <sstream>
#include <iomanip>
#include <stdexcept>
namespace wolfsymb::neural {
void Scheduler::validate() const {
    if(input.size()!=414*2 || bias.size()!=2 || op.size()!=394*11*2 || inner.size()!=394*6*2 || coeff.size()!=394*3*2)
        throw std::invalid_argument("scheduler tensor shape mismatch");
    for(const auto* weights:{&input,&bias,&op,&inner,&coeff})
        for(float value:*weights)if(!std::isfinite(value))throw std::invalid_argument("non-finite scheduler weights");
}
std::array<float,2> Scheduler::predict(const ControllerFeatures& f,long horizon) const {
    if(horizon<1 || horizon>8)throw std::invalid_argument("scheduler horizon must be 1..8");
    for(float value:f)if(!std::isfinite(value))throw std::runtime_error("non-finite scheduler features");
    const float hf=float(horizon)/8;
    std::array<float,2> result{bias[0],bias[1]};
    for(size_t j=0;j<2;++j){for(size_t k=0;k<413;++k)result[j]+=f[k]*input[k*2+j];result[j]+=hf*input[413*2+j];}
    auto context=[&](size_t k){return k<384?f[k]:k<393?f[k+19]:hf;};
    auto add=[&](const std::vector<float>& weights,size_t count,auto tag){
        for(size_t i=0;i<count;++i)if(tag(i)!=0){
            for(size_t j=0;j<2;++j){float sum=0;for(size_t k=0;k<394;++k)sum+=context(k)*weights[(k*count+i)*2+j];result[j]+=sum*tag(i);}
        }
    };
    add(op,11,[&](size_t i){return f[i<10?384+i:412];});
    add(inner,6,[&](size_t i){return f[394+i];});add(coeff,3,[&](size_t i){return f[400+i];});
    for(float value:result)if(!std::isfinite(value))throw std::runtime_error("non-finite scheduler prediction");
    return result;
}
double scheduler_score(double ratio,long prefix,const std::array<float,2>& prediction,long horizon,double log_seconds,double remaining) {
    if(!std::isfinite(ratio) || ratio<=0 || prefix<0 || horizon<1 || horizon>8 || !std::isfinite(log_seconds)
       || !std::isfinite(remaining) || remaining<=0 || !std::isfinite(prediction[0]) || !std::isfinite(prediction[1]))
        throw std::runtime_error("scheduler score contract");
    return ratio*std::clamp(double(prediction[0]),0.,16.)+.01*(prefix+std::clamp(double(prediction[1])*8,1.,double(horizon)))
           +.1*std::exp2(std::clamp(log_seconds,-30.,30.))/std::max(1e-6,remaining);
}
namespace {
struct Local {
    std::array<float,96> f{};
    std::array<double,72> numeric{};
    ExpressionSet symbols;
    ExpressionMap<double> variable_log_counts;
    long leaves=1, depth=0, numbers=0, negative=0, triangles=0;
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
        x.leaves+=v.leaves;x.depth=std::max(x.depth,v.depth+1);x.numbers+=v.numbers;x.negative+=v.negative;x.triangles+=v.triangles;
        for(size_t i=0;i<72;++i)x.numeric[i]+=v.numeric[i];
        for(const auto& [symbol,value]:v.variable_log_counts){auto it=x.variable_log_counts.find(symbol);if(it==x.variable_log_counts.end())x.variable_log_counts[symbol]=value;else it->second=std::max(it->second,value)+std::log1p(std::exp(-std::abs(it->second-value)));}
    }
    if(kind==1){x.symbols.insert(e);x.variable_log_counts[e]=0;}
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
    if(kind==4){auto exponent=KernelBridge::power(e);x.f[10]=std::tanh(double(exponent)/8);x.f[11]=exponent<0;x.negative+=exponent<0;x.variable_log_counts=memo.at(children[0]).variable_log_counts;
        if(!exponent)x.variable_log_counts.clear();else for(auto& [symbol,value]:x.variable_log_counts)value+=std::log(double(std::abs(exponent)));}
    x.f[5]=std::log1p(children.size());x.f[6]=std::log1p(x.leaves);x.f[7]=double(x.depth)/16;x.f[8]=std::log1p(x.symbols.size());
    long occurrences=0;for(const auto& c:children)occurrences+=memo.at(c).symbols.size();
    x.f[9]=std::log1p(occurrences);x.f[15]=std::log1p(x.numbers);
    for(size_t i=0;i<72;++i)x.f[16+i]=x.numeric[i]/std::max(1L,x.numbers);
    size_t v=x.symbols.size();if(v>32)throw std::length_error("arithmetic encoder variable bound");
    if(kind!=2){double degree=v?v-1:0;x.triangles+=v>2?v*(v-1)*(v-2)/6:0;double relation[]={double(v),double(v)*degree/2,double(x.triangles),degree,double(v)*degree*degree,double(x.negative),double(v),double(x.numbers)};
        for(size_t i=0;i<8;++i)x.f[88+i]=std::log1p(relation[i]);return x;}
    std::vector<Expression> variables(x.symbols.begin(),x.symbols.end());
    if(v>32)throw std::length_error("arithmetic encoder variable bound");
    std::vector<std::vector<int>> matrix(v,std::vector<int>(v));
    auto terms=kind==2?children:std::vector<Expression>{e};long total=0;
    for(const auto& term:terms){const auto& syms=term==e?x.symbols:memo.at(term).symbols;total+=syms.size();
        for(size_t i=0;i<v;++i)if(syms.count(variables[i]))for(size_t j=0;j<v;++j)if(i!=j && syms.count(variables[j]))++matrix[i][j];}
    long edge=0,tri=0,maximum=0,square=0;
    for(size_t i=0;i<v;++i){long deg=0;for(size_t j=0;j<v;++j){edge+=matrix[i][j];deg+=matrix[i][j]>0;
        for(size_t k=0;k<v;++k)if(i<j && j<k && matrix[i][j] && matrix[j][k] && matrix[k][i])++tri;}
        maximum=std::max(maximum,deg);square+=deg*deg;}
    x.triangles+=tri;double relation[]={double(v),double(edge)/2,double(x.triangles),double(maximum),double(square),double(x.negative),double(total),double(x.numbers)};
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
ActionIdentityContext::ActionIdentityContext(const Expression& initial,const Expression& source,const Limits& limits)
 :source_digest(KernelBridge::digest(source)),catalogue(limits.catalogue) {
    digests[source]=source_digest;
    if(catalogue=="v1")return;
    std::map<std::string,std::string> guards;Session walk(0);
    for(const auto& expr:{initial,source}){auto snapshot=walk.snapshot(expr,limits);for(const auto& node:snapshot->nodes)if(KernelBridge::node_kind(node)==4 && KernelBridge::power(node)<0){
        auto base=KernelBridge::args(node)[0];if(KernelBridge::node_kind(base)==0)continue;auto key=KernelBridge::digest(base);
        guards[key]="{\"digest\":"+quote(key)+",\"expression\":"+quote(KernelBridge::surface(base))+",\"expression_cbor\":"+quote(base64(KernelBridge::cbor(base)))+",\"kind\":\"nonzero\"}";
    }}
    std::string domain="[";bool first=true;for(const auto& [key,json]:guards){if(!first)domain+=",";first=false;domain+=json;}domain+="]";
    domain_digest=sha256_hex(domain);
}
std::string ActionIdentityContext::id(const NativeAction& a) {
    auto digest=[&](const Expression& e)->const std::string& {auto found=digests.find(e);if(found==digests.end())found=digests.emplace(e,KernelBridge::digest(e)).first;return found->second;};
    auto target=digest(a.target);
    const std::string schema="\"schema\":\"wolfsymb-neural/experimental-1\"";
    if(catalogue=="v1")return sha256_hex("{\"operation\":"+quote(a.operation)+","+schema+",\"source\":"+quote(source_digest)+",\"target\":"+quote(target)+",\"version\":\"rational-macros/1\"}");
    std::string subset="[";for(size_t i=0;i<a.subset.size();++i){if(i)subset+=",";subset+=std::to_string(a.subset[i]);}subset+="]";
    std::string args="{\"coeff_op\":"+quote(a.coeff_op)+",\"inner_op\":"+quote(a.inner_op)+",\"subset\":"+subset+",\"variable\":"+quote(a.variable?digest(a.variable):"")+"}";
    auto version=catalogue=="v3"?"rational-macros/3":"rational-macros/2.1";
    return sha256_hex("{\"arguments\":"+args+",\"domain_digest\":"+quote(domain_digest)+",\"operation\":"+quote(a.operation)+","+schema+",\"source\":"+quote(source_digest)+",\"target\":"+quote(target)+",\"version\":"+quote(version)+"}");
}
std::string controller_action_id(const NativeAction& a,const Expression& initial,const Limits& limits) {
    return ActionIdentityContext(initial,a.source,limits).id(a);
}
struct ControllerFeatureCache::Impl { ExpressionMap<Local> memo;size_t maximum=0; };
ControllerFeatureCache::ControllerFeatureCache(size_t entries):impl(std::make_shared<Impl>()){impl->maximum=entries;}
void ControllerFeatureCache::clear(){impl->memo.clear();}
size_t ControllerFeatureCache::size()const{return impl->memo.size();}
void Controller::validate() const {
    if(width>64 || (width && width<1))throw std::invalid_argument("controller width bound");
    size_t h=width?width:3;
    if((dimension!=412 && dimension!=413) || input.size()!=dimension*h || bias.size()!=h || (width?(output.size()!=width*3 || output_bias.size()!=3):(!output.empty() || !output_bias.empty())))
        throw std::invalid_argument("controller tensor shape mismatch");
    if(!policy_op.empty() || !policy_inner.empty() || !policy_coeff.empty())
        if(policy_op.size()!=393*(dimension==413?11:10) || policy_inner.size()!=393*6 || policy_coeff.size()!=393*3)throw std::invalid_argument("conditional tensor shape mismatch");
    for(const auto* data:{&input,&bias,&output,&output_bias,&policy_op,&policy_inner,&policy_coeff})for(float x:*data)if(!std::isfinite(x))throw std::invalid_argument("non-finite controller weights");
}
std::array<float,3> Controller::predict(const ControllerFeatures& f) const {
    size_t h=width?width:3;std::array<float,64> hidden{};std::copy(bias.begin(),bias.end(),hidden.begin());
    for(size_t i=0;i<dimension;++i)if(f[i]!=0)for(size_t j=0;j<h;++j)hidden[j]+=f[i]*input[i*h+j];
    for(float x:hidden)if(!std::isfinite(x))throw std::runtime_error("non-finite controller hidden scores");
    std::array<float,3> result{};
    if(width){for(auto& x:hidden)x=std::tanh(x);for(size_t j=0;j<3;++j){result[j]=output_bias[j];for(size_t i=0;i<h;++i)result[j]+=hidden[i]*output[i*3+j];}}
    else std::copy_n(hidden.begin(),3,result.begin());
    if(!policy_op.empty()){
        // Candidate tags are sparse one-hots. Keep the general dense-input
        // specification for parity tests, but never multiply known zeros.
        struct Tag {const float* column;float value;size_t stride;};std::vector<Tag> active;
        size_t operations=dimension==413?11:10;
        for(size_t j=0;j<operations;++j)if(float tag=f[j==10?412:384+j];tag!=0)active.push_back({policy_op.data()+j,tag,operations});
        for(size_t j=0;j<6;++j)if(float tag=f[394+j];tag!=0)active.push_back({policy_inner.data()+j,tag,6});
        for(size_t j=0;j<3;++j)if(float tag=f[400+j];tag!=0)active.push_back({policy_coeff.data()+j,tag,3});
        for(size_t context=0;context<393;++context){float value=f[context<384?context:context+19];if(!value)continue;
            for(const auto& tag:active)result[0]+=value*tag.column[context*tag.stride]*tag.value;
        }
    }
    for(float x:result)if(!std::isfinite(x))throw std::runtime_error("non-finite controller scores");return result;
}
std::vector<ControllerFeatures> controller_features(const Expression& e,const std::vector<NativeAction>& actions,const Limits& b,const std::string& measure,const std::string& form,ControllerFeatureCache* cache,const std::vector<Expression>* ordered) {

    Session walk(0);std::shared_ptr<Snapshot> state;if(!ordered){state=walk.snapshot(e,b);ordered=&state->nodes;}ExpressionMap<Local> memo;
    for(const auto& node:*ordered){
        if(cache && cache->impl->memo.count(node)){memo.emplace(node,cache->impl->memo.at(node));continue;}
        auto value=describe(node,memo);memo.emplace(node,value);
        if(cache && cache->impl->maximum){if(cache->size()>=cache->impl->maximum)cache->clear();cache->impl->memo.emplace(node,std::move(value));}
    }
    const std::vector<std::string> ops={"factor","cancel","together","expand","factor_content","merge_terms","num","den","collect","apart","horner"};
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
        size_t selected_count=n,other_count=m;
        if(a.variable){selected_count=0;for(const auto& term:terms)selected_count+=memo.at(term).symbols.count(a.variable);other_count=terms.size()-selected_count;}
        if(n || a.variable)for(size_t i=0;i<terms.size();++i){bool yes=a.variable?memo.at(terms[i]).symbols.count(a.variable):std::find(a.subset.begin(),a.subset.end(),int(i))!=a.subset.end();const auto& local=memo.at(terms[i]);
            (yes?selected:other).insert(local.symbols.begin(),local.symbols.end());
            for(size_t j=0;j<96;++j)f[(yes?192:288)+j]+=double(local.f[j])/(yes?selected_count:other_count);}
        auto position=[](const std::vector<std::string>& list,const std::string& value){auto it=std::find(list.begin(),list.end(),value);if(it==list.end())throw std::invalid_argument("unsupported controller action");return it-list.begin();};
        f[a.operation=="horner" && b.catalogue=="v3"?412:384+position(ops,a.operation)]=1;f[394+position(inner,a.inner_op)]=1;f[400+position(coeff,a.coeff_op)]=1;
        long shared=0;for(const auto& s:selected)shared+=other.count(s);
        f[403]=std::log1p(n);f[404]=std::log1p(shared);if(a.variable){auto found=memo.at(a.target).variable_log_counts.find(a.variable);if(found==memo.at(a.target).variable_log_counts.end())throw std::invalid_argument("absent action variable");auto value=found->second;f[405]=std::max(value,0.)+std::log1p(std::exp(-std::abs(value)));}
        f[406]=!form.empty();f[407]=measure=="leaf_count";f[408]=measure=="dag_size";f[409]=measure=="term_count";f[410]=measure=="depth";f[411]=1;
        out.push_back(f);
    }return out;
}
}
