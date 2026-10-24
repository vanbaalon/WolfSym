#pragma once
#include <array>
#include <vector>
#include "neural/runtime.hpp"
namespace wolfsymb::neural {
constexpr size_t controller_dimension=412;
using ControllerFeatures=std::array<float,413>;
// Flat row-major F32 weights are checked at installation. No Python/ML runtime.
struct Controller {
    size_t width=0, dimension=controller_dimension;
    std::vector<float> input, bias, output, output_bias, policy_op, policy_inner, policy_coeff;
    Controller()=default;
    Controller(size_t h,std::vector<float> w,std::vector<float> b,std::vector<float> o,std::vector<float> ob,size_t dim=controller_dimension,std::vector<float> po={},std::vector<float> pi={},std::vector<float> pc={})
      :width(h),dimension(dim),policy_op(std::move(po)),policy_inner(std::move(pi)),policy_coeff(std::move(pc)),input(std::move(w)),bias(std::move(b)),output(std::move(o)),output_bias(std::move(ob)){validate();}
    void validate() const;
    std::array<float,3> predict(const ControllerFeatures&) const; // benefit, log2 seconds, stop
};
// Optional sidecar: terminal ratio and remaining_steps/8 for horizon 1..8.
// No old controller output is reinterpreted. All weights are checked F32.
struct Scheduler {
    std::vector<float> input, bias, op, inner, coeff;
    Scheduler(std::vector<float> w,std::vector<float> b,std::vector<float> o,
              std::vector<float> i,std::vector<float> c)
      :input(std::move(w)),bias(std::move(b)),op(std::move(o)),inner(std::move(i)),coeff(std::move(c)){validate();}
    void validate() const;
    std::array<float,2> predict(const ControllerFeatures&,long horizon) const;
};
double scheduler_score(double source_ratio,long prefix_depth,const std::array<float,2>& prediction,
                       long horizon,double log_seconds,double remaining_seconds);
struct ControllerFeatureCache {
    struct Impl;
    std::shared_ptr<Impl> impl;
    explicit ControllerFeatureCache(size_t entries=4096);
    void clear();
    size_t size() const;
};
struct ActionIdentityContext {
    std::string source_digest,domain_digest,catalogue;
    ExpressionMap<std::string> digests;
    ActionIdentityContext(const Expression& initial,const Expression& source,const Limits&);
    std::string id(const NativeAction&);
};
std::string controller_action_id(const NativeAction&,const Expression& initial,const Limits&);
std::vector<ControllerFeatures> controller_features(const Expression&,const std::vector<NativeAction>&,
                                                  const Limits&,const std::string& measure="leaf_count",const std::string& form="",ControllerFeatureCache* cache=nullptr,const std::vector<Expression>* ordered=nullptr);
}
