#pragma once
#include <array>
#include <vector>
#include "neural/runtime.hpp"
namespace wolfsymb::neural {
constexpr size_t controller_dimension=412;
using ControllerFeatures=std::array<float,controller_dimension>;
// Flat row-major F32 weights are checked at installation. No Python/ML runtime.
struct Controller {
    size_t width=0;
    std::vector<float> input, bias, output, output_bias;
    void validate() const;
    std::array<float,3> predict(const ControllerFeatures&) const; // benefit, log2 seconds, stop
};
std::string controller_action_id(const NativeAction&,const Expression& initial,const Limits&);
std::vector<ControllerFeatures> controller_features(const Expression&,const std::vector<NativeAction>&,
                                                  const Limits&,const std::string& measure="leaf_count",const std::string& form="");
}
