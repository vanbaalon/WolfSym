#include <catch2/catch_test_macros.hpp>
#include <future>
#include "neural/runtime.hpp"
#include "neural/controller.hpp"
#include <limits>
#include <set>
using namespace wolfsymb::neural;
TEST_CASE("contextual candidates preserve recent targets and reject foreign nodes", "[neural][candidate-context]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"contextX"),y=wolfsymb::symbol(c,"contextY");
    auto big=wolfsymb::pow_si(wolfsymb::add(wolfsymb::pow_si(x,2),y),4),small=wolfsymb::pow_si(wolfsymb::sub(y,c->one()),2);
    auto e=wolfsymb::add(big,small);
    Limits b;b.seconds=30;b.catalogue="v3";b.max_candidates=2;b.max_subsets=2;
    Session s;s.search_profile("audit-lazy");
    auto ids=[&](const auto& panel){std::vector<std::string> out;for(const auto& a:panel.first)out.push_back(controller_action_id(a,e,b));return out;};
    REQUIRE(ids(s.enumerate_context(e,b))==ids(s.enumerate(e,b)));
    auto changed=s.enumerate_context(e,b,"all",{small});
    REQUIRE(ids(changed)==ids(s.enumerate(e,b,false,{small})));
    REQUIRE(std::any_of(changed.first.begin(),changed.first.end(),[&](const auto& a){return a.target==small;}));
    auto root=s.enumerate_context(e,b,"all",{small},true);
    for(const auto& a:root.first)REQUIRE(a.target==e);
    REQUIRE_THROWS_AS(s.enumerate_context(e,b,"all",{small,small}),std::invalid_argument);
    REQUIRE_THROWS_AS(s.enumerate_context(e,b,"all",{wolfsymb::symbol(c,"foreignNode")}),std::invalid_argument);
    s.clear();REQUIRE(ids(s.enumerate_context(e,b,"all",{small}))==ids(changed));
}

TEST_CASE("traced enumeration context reproduces native catalogue order", "[neural][candidate-context]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"panelX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),c->one()),wolfsymb::sub(x,c->one()));
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=24;b.max_candidates=4;b.max_subsets=4;
    Session s;s.search_profile("audit-lazy",512);s.decision_trace(10000,1u<<20,true);
    auto out=s.search(e,b);REQUIRE(out.decision_omitted==0);
    std::map<std::string,Expression> sources;
    bool context=false,proposal=false;
    for(const auto& event:out.decision_events){
        if(event.kind=="expand")sources[event.source]=KernelBridge::from_cbor(event.state_cbor);
        if(event.kind=="enumerate"){
            REQUIRE(event.has_context);const auto& observed=event.context;context=true;
            REQUIRE(observed.identity_root==KernelBridge::digest(e));REQUIRE(observed.stage=="all");
            REQUIRE(observed.depth_remaining==b.max_depth-event.depth);
            auto source=sources.at(event.source);Session fresh;
            fresh.search_profile("audit-lazy");auto snap=fresh.snapshot(source,b);std::vector<Expression> recent;
            for(const auto& digest:observed.recent){
                auto found=std::find_if(snap->nodes.begin(),snap->nodes.end(),[&](const auto& n){return KernelBridge::digest(n)==digest;});
                REQUIRE(found!=snap->nodes.end());recent.push_back(*found);
            }
            auto panel=fresh.enumerate_context(source,b,observed.stage,recent,observed.root_only);
            REQUIRE(panel.second==observed.complete);REQUIRE(long(panel.first.size())==event.cost);
        }
        if(event.kind=="proposal"){REQUIRE(event.target.size()==64);proposal=true;}
    }
    REQUIRE(context);REQUIRE(proposal);
}

TEST_CASE("owning denominator memoization preserves actions and fixed-work search", "[neural][proposal-memoization]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"memoX"),y=wolfsymb::symbol(c,"memoY"),z=wolfsymb::symbol(c,"memoZ");
    auto a=wolfsymb::div(c->one(),wolfsymb::add(x,y)),d=wolfsymb::div(c->one(),wolfsymb::add(x,z));
    auto e=wolfsymb::add(a,d),f=wolfsymb::add(e,c->one());
    Limits b;b.seconds=30;b.catalogue="v3";b.max_candidates=8;b.max_subsets=8;b.max_actions=64;
    Session plain,memo;plain.search_profile("audit-lazy");memo.search_profile("audit-lazy");memo.proposal_memoization(true);
    auto keys=[&](Session& s,const Expression& value){auto [actions,complete]=s.enumerate(value,b);std::vector<std::string> ids;
        for(const auto& action:actions)ids.push_back(controller_action_id(action,value,b));return std::make_pair(ids,complete);};
    REQUIRE(keys(plain,e)==keys(memo,e));REQUIRE(keys(plain,f)==keys(memo,f));
    REQUIRE(memo.cache_info().at("denominator_hits")>0);REQUIRE(memo.cache_info().at("denominator_entries")>0);
    REQUIRE(memo.cache_info().at("denominator_bytes")<=memo.cache_info().at("max_bytes")/8);
    REQUIRE(memo.cache_info().at("bytes_estimate")<=memo.cache_info().at("max_bytes"));
    plain.clear();memo.clear();REQUIRE(memo.cache_info().at("denominator_entries")==0);
    for(auto* s:{&plain,&memo})s->decision_trace(10000,8u<<20);
    auto p=plain.search(f,b),m=memo.search(f,b);REQUIRE(p.value==m.value);REQUIRE(p.stats.actions_attempted==m.stats.actions_attempted);
    std::vector<std::string> left,right;for(const auto& event:p.decision_events)if(event.kind=="attempt")left.push_back(event.action);
    for(const auto& event:m.decision_events)if(event.kind=="attempt")right.push_back(event.action);REQUIRE(left==right);
    REQUIRE(m.stats.denominator_cache_hits>0);REQUIRE(m.stats.denominator_calls>=m.stats.denominator_cache_hits);
    memo.proposal_memoization(false);REQUIRE(memo.cache_info().at("denominator_entries")==0);
    Session tiny(1024);tiny.search_profile("audit-lazy");tiny.proposal_memoization(true);auto t=tiny.search(f,b);
    REQUIRE(KernelBridge::equal(f,t.value));REQUIRE(tiny.cache_info().at("denominator_bytes")<=128);
}
TEST_CASE("deferred attempts retry once within original action depth and queue bounds", "[neural][attempt-retries]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"retryX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),c->one()),wolfsymb::sub(x,c->one()));
    NativeAction factor{e,e,"factor",{},{},"",""};
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=3;b.max_candidates=1;b.max_subsets=0;b.max_depth=1;
    for(size_t bytes:{size_t(1024),size_t(256u<<20)}) {
        Session s(bytes);s.search_profile("audit-lazy");s.decision_trace(10000,8u<<20);s.pending_oracle({factor});
        s.attempt_limits(1e-9,0);s.attempt_retries(1,.75,1,2);
        auto out=s.search(e,b);REQUIRE(out.stats.attempt_retries==1);REQUIRE(out.stats.actions_attempted==3);
        REQUIRE(out.stats.retry_successes==1);REQUIRE(out.stats.retry_improvements==1);
        REQUIRE(out.stats.retry_pending_peak<=2);REQUIRE(out.stats.prepare_timeouts+out.stats.check_timeouts==out.stats.attempt_timeouts);
        REQUIRE(out.stats.max_depth_reached==1);REQUIRE(out.cost_after<out.cost_before);REQUIRE(KernelBridge::equal(e,out.value));
        REQUIRE_FALSE(out.complete);REQUIRE(out.trace.size()==1);REQUIRE(out.trace[0].action.source==e);
        REQUIRE(out.trace[0].action.operation=="factor");
        std::vector<std::string> attempted;for(const auto& event:out.decision_events)if(event.kind=="attempt")attempted.push_back(event.action);
        REQUIRE(attempted.size()==3);REQUIRE(attempted[0]==attempted[2]);REQUIRE(attempted[0]!=attempted[1]);
        b.max_actions=2;s.clear();auto short_run=s.search(e,b);REQUIRE(short_run.stats.attempt_retries==0);REQUIRE(short_run.value==e);
        b.max_actions=3;b.seconds=0;s.clear();auto zero=s.search(e,b);REQUIRE(zero.stats.attempt_retries==0);REQUIRE(zero.stats.actions_attempted==0);b.seconds=30;
    }
    Session bounded;bounded.search_profile("audit-lazy");bounded.decision_trace(10000,8u<<20);
    bounded.attempt_limits(1e-9,0);bounded.attempt_retries(1e-9,0,1,1);b.max_actions=16;
    auto failed=bounded.search(e,b);REQUIRE(failed.stats.retry_pending_peak<=1);REQUIRE(failed.stats.retry_discarded>0);
    std::map<std::string,int> repeats;for(const auto& event:failed.decision_events)if(event.kind=="attempt")++repeats[event.action];
    for(const auto& [id,count]:repeats)REQUIRE(count<=2);
    REQUIRE(failed.stats.retry_successes==0);REQUIRE(failed.value==e);
    REQUIRE_THROWS_AS(bounded.attempt_retries(-1),std::invalid_argument);
    REQUIRE_THROWS_AS(bounded.attempt_retries(1,0,0),std::invalid_argument);
    REQUIRE_THROWS_AS(bounded.attempt_retries(1,0,1,1025),std::invalid_argument);
    bounded.attempt_limits(0,0);REQUIRE_THROWS_AS(bounded.search(e,b),std::invalid_argument);
}
TEST_CASE("attempt limits censor work without caching mathematical impossibility", "[neural][attempt-limits]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"attemptX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),c->one()),wolfsymb::sub(x,c->one()));
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=1;
    Session s;s.search_profile("audit-lazy");s.attempt_limits(1e-9,0);
    NativeAction factor{e,e,"factor",{},{},"",""};s.pending_oracle({factor});
    auto limited=s.search(e,b);REQUIRE(limited.stats.attempt_timeouts==1);REQUIRE(limited.value==e);REQUIRE_FALSE(limited.complete);
    REQUIRE(limited.stats.actions_attempted==1);REQUIRE(limited.stats.pruning);REQUIRE(limited.stats.attempt_overrun_seconds>=0);
    s.attempt_limits(0,0);auto retried=s.apply(e,factor,b);REQUIRE(KernelBridge::equal(e,retried));
    REQUIRE(KernelBridge::statistics(retried).leaf_count<KernelBridge::statistics(e).leaf_count);
    REQUIRE_THROWS_AS(s.attempt_limits(-1,0),std::invalid_argument);
    REQUIRE_THROWS_AS(s.attempt_limits(0,1.1),std::invalid_argument);
    s.attempt_limits(1,0);REQUIRE_THROWS_AS(s.search(e,b,"leaf_count","b4"),std::invalid_argument);
}
TEST_CASE("a capped attempt can hand off before the ordinary plateau threshold", "[neural][attempt-limits]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"timeoutHandoffX"),y=wolfsymb::symbol(c,"timeoutHandoffY");
    auto e=wolfsymb::pow_si(wolfsymb::add(x,y),3);
    auto model=std::make_shared<Controller>();model->dimension=413;model->input.assign(413*3,0);model->bias={1,-30,0};model->validate();
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=2;
    Session s;s.search_profile("audit-lazy");s.install_controller(model);s.neural_handoff(1000000,3600,0,8,true);
    REQUIRE_THROWS_AS(s.search(e,b,"leaf_count","neural"),std::invalid_argument);
    s.attempt_limits(1e-9,.25);auto out=s.search(e,b,"leaf_count","neural");
    REQUIRE(out.stats.handoff_status=="active");REQUIRE(out.stats.handoff_reason=="attempt_timeout");
    REQUIRE(out.stats.handoff_actions==1);REQUIRE(out.stats.actions_attempted==2);REQUIRE(out.stats.attempt_timeouts==2);
    REQUIRE(out.stats.handoff_scored>0);REQUIRE(out.stats.handoff_scored<=8);REQUIRE(out.value==e);
}
TEST_CASE("deterministic-first handoff preserves B2 until a checked-progress plateau", "[neural][handoff]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"handoffX"),y=wolfsymb::symbol(c,"handoffY");
    auto e=wolfsymb::add(wolfsymb::pow_si(wolfsymb::add(x,y),3),wolfsymb::div(c->one(),wolfsymb::add(x,c->one())));
    auto model=std::make_shared<Controller>();model->dimension=413;model->input.assign(413*3,0);
    model->bias={.05f,-30,0};model->input[(384+3)*3]=.8f;model->validate();
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=48;b.max_states=128;b.max_candidates=4;b.max_subsets=4;b.max_depth=5;
    auto attempts=[](const NativeResult& out){std::vector<std::string> ids;for(const auto& e:out.decision_events)if(e.kind=="attempt")ids.push_back(e.action);return ids;};
    Session baseline;baseline.search_profile("audit-lazy",512);baseline.decision_trace(16384,16u<<20);auto reference=baseline.search(e,b);
    Session waiting;waiting.search_profile("audit-lazy",512);waiting.decision_trace(16384,16u<<20);
    waiting.install_controller(model);waiting.baseline_reserve(4);waiting.neural_handoff(1000000,0,0,8);
    auto unchanged=waiting.search(e,b,"leaf_count","neural");
    REQUIRE(unchanged.stats.handoff_status=="waiting");REQUIRE(unchanged.stats.controller_calls==0);
    REQUIRE(unchanged.stats.baseline_reserved_actions==0);REQUIRE(attempts(unchanged)==attempts(reference));REQUIRE(unchanged.value==reference.value);
    for(size_t bytes:{size_t(1024),size_t(8192),size_t(65536)}) {
        Session base(bytes),small(bytes);
        for(auto* s:{&base,&small}){s->search_profile("audit-lazy",512);s->decision_trace(16384,16u<<20);}
        small.install_controller(model);small.neural_handoff(1000000,0,0,8);
        auto a=base.search(e,b),z=small.search(e,b,"leaf_count","neural");
        REQUIRE(attempts(a)==attempts(z));REQUIRE(a.value==z.value);REQUIRE(z.stats.controller_calls==0);
    }
    Session hybrid;hybrid.search_profile("audit-lazy",512);hybrid.decision_trace(16384,16u<<20);
    hybrid.install_controller(model);hybrid.neural_handoff(2,0,0,8);auto out=hybrid.search(e,b,"leaf_count","neural");
    REQUIRE(out.stats.handoff_status=="active");REQUIRE(out.stats.handoff_actions>=2);
    REQUIRE(out.stats.handoff_scored>0);REQUIRE(out.stats.handoff_scored<=8);REQUIRE(out.stats.handoff_repriced>0);
    REQUIRE(out.stats.actions_attempted<=b.max_actions);REQUIRE(KernelBridge::equal(e,out.value));REQUIRE(out.cost_after<=out.cost_before);
    auto before=attempts(out),expected=attempts(reference);REQUIRE(before.size()>=size_t(out.stats.handoff_actions));
    REQUIRE(std::equal(before.begin(),before.begin()+out.stats.handoff_actions,expected.begin()));
    long actions=0,last_improvement=0;bool switched=false;
    for(const auto& event:out.decision_events){
        if(event.kind=="attempt")++actions;
        if(event.kind=="incumbent")last_improvement=actions;
        if(event.kind=="guidance")REQUIRE(switched);
        if(event.kind=="handoff"){REQUIRE_FALSE(switched);switched=true;REQUIRE(actions-last_improvement>=2);}
    }
    REQUIRE(switched);REQUIRE(out.decision_omitted==0);
    hybrid.clear();b.seconds=0;auto zero=hybrid.search(e,b,"leaf_count","neural");
    REQUIRE(zero.stats.handoff_status=="waiting");REQUIRE(zero.stats.controller_calls==0);REQUIRE(zero.value==e);
    b.seconds=30;hybrid.neural_handoff(1,0,3600,8);auto insufficient=hybrid.search(e,b,"leaf_count","neural");
    REQUIRE(insufficient.stats.handoff_status=="waiting");REQUIRE(insufficient.stats.controller_calls==0);
    hybrid.clear_handoff();REQUIRE(hybrid.search(e,b,"leaf_count","neural").stats.handoff_status=="disabled");
}
TEST_CASE("handoff restores deterministic pending priorities after nonfinite inference", "[neural][handoff]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"badHandoffX"),y=wolfsymb::symbol(c,"badHandoffY");
    auto e=wolfsymb::add(wolfsymb::pow_si(wolfsymb::add(x,y),3),wolfsymb::div(c->one(),wolfsymb::add(x,c->one())));
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=32;b.max_candidates=4;b.max_subsets=4;
    auto model=std::make_shared<Controller>();model->dimension=413;model->input.assign(413*3,0);
    model->bias={std::numeric_limits<float>::max(),-30,0};model->input[411*3]=std::numeric_limits<float>::max();model->validate();
    Session base,bad;for(auto* s:{&base,&bad}){s->search_profile("audit-lazy",512);s->decision_trace(16384,16u<<20);}
    auto reference=base.search(e,b);bad.install_controller(model);bad.neural_handoff(1,0,0,16);bad.baseline_reserve(4);
    auto out=bad.search(e,b,"leaf_count","neural");REQUIRE(out.stats.handoff_status=="fallback");
    REQUIRE_FALSE(out.stats.controller_fallback.empty());REQUIRE(out.stats.handoff_repriced==0);REQUIRE(out.value==reference.value);
    std::vector<std::string> want,got;for(const auto& e:reference.decision_events)if(e.kind=="attempt")want.push_back(e.action);
    for(const auto& e:out.decision_events)if(e.kind=="attempt")got.push_back(e.action);REQUIRE(got==want);
    REQUIRE_THROWS_AS(bad.neural_handoff(0),std::invalid_argument);
    REQUIRE_THROWS_AS(bad.neural_handoff(1,-1),std::invalid_argument);
    REQUIRE_THROWS_AS(bad.neural_handoff(1,0,0,1025),std::invalid_argument);
    REQUIRE_THROWS_AS(bad.search(e,b),std::invalid_argument);
    b.catalogue="v2";REQUIRE_THROWS_AS(bad.search(e,b,"leaf_count","neural"),std::invalid_argument);
}
TEST_CASE("cheap typed proposals preserve exact catalogues including cancelled denominators", "[neural][typed-proposals]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"cheapX"),y=wolfsymb::symbol(c,"cheapY");
    auto one=c->one();
    auto rational=wolfsymb::add(wolfsymb::div(wolfsymb::pow_si(x,2),wolfsymb::add(y,one)),wolfsymb::div(x,y));
    auto cancelled=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),one),wolfsymb::sub(x,one));
    auto high=wolfsymb::mul(wolfsymb::pow_si(x,3),wolfsymb::pow_si(wolfsymb::add(x,one),3));
    Limits b;b.seconds=30;b.max_subsets=2;b.max_candidates=4;b.max_power=4;
    for(const auto& e:{rational,cancelled,high})for(const std::string catalogue:{"v1","v2","v3"})for(size_t bytes:{size_t(1),size_t(256u<<20)}) {
        b.catalogue=catalogue;Session s(bytes);s.search_profile("audit-lazy");
        std::pair<std::vector<NativeAction>,bool> cheap;
        {AlgebraProfile algebra;cheap=s.enumerate(e,b,false,{},"cheap");REQUIRE(algebra.seconds==0);}
        REQUIRE(s.cache_info().at("proposal_entries")==0);
        auto deferred=s.enumerate(e,b,false,{},"deferred"),all=s.enumerate(e,b);
        auto keys=[&](const std::vector<NativeAction>& actions){std::set<std::string> ids;
            for(const auto& a:actions){REQUIRE(a.source==e);REQUIRE(ids.insert(controller_action_id(a,e,b)).second);}return ids;};
        auto got=keys(cheap.first);for(const auto& id:keys(deferred.first))REQUIRE(got.insert(id).second);
        REQUIRE(got==keys(all.first));REQUIRE((cheap.second && deferred.second)==all.second);
        REQUIRE(keys(s.enumerate(e,b,false,{},"deferred").first)==keys(deferred.first));
        auto has=[&](const auto& actions,const std::string& op){return std::any_of(actions.begin(),actions.end(),[&](const auto& a){return a.target==e && a.variable==x && a.operation==op;});};
        if(catalogue!="v1") {
            if(e==cancelled){REQUIRE_FALSE(has(cheap.first,"collect"));REQUIRE(has(deferred.first,"collect"));}
            else {REQUIRE(has(cheap.first,"collect"));REQUIRE_FALSE(has(deferred.first,"collect"));}
        }
        if(catalogue=="v3" && e==rational)REQUIRE(has(cheap.first,"horner"));
        if(catalogue=="v3" && e==high){REQUIRE_FALSE(has(cheap.first,"horner"));REQUIRE_FALSE(cheap.second);}
    }
}
TEST_CASE("typed proposals allow collect and Horner as the first depth-one move", "[neural][typed-proposals]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"firstTypedX"),y=wolfsymb::symbol(c,"firstTypedY");
    auto e=wolfsymb::add(wolfsymb::div(wolfsymb::pow_si(x,2),wolfsymb::add(y,c->one())),wolfsymb::div(x,y));
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=1;b.max_depth=1;
    for(const std::string op:{"collect","horner"}) {
        Session s;s.search_profile("audit-lazy");s.proposal_schedule("typed");s.decision_trace(4096,1u<<20);
        s.pending_oracle({NativeAction{e,e,op,{},x,"",""}});
        auto out=s.search(e,b);REQUIRE(out.stats.actions_attempted==1);REQUIRE(out.stats.oracle_hits==1);
        auto first=std::find_if(out.decision_events.begin(),out.decision_events.end(),[](const auto& e){return e.kind=="attempt";});
        REQUIRE(first!=out.decision_events.end());REQUIRE(first->operation==op);REQUIRE(first->depth==0);
        REQUIRE_FALSE(out.stats.enumeration_complete);REQUIRE(KernelBridge::equal(e,out.value));
        REQUIRE(std::none_of(out.decision_events.begin(),first,[](const auto& e){return e.kind=="proposal_resume";}));
    }
    Session s;s.search_profile("audit-lazy",512,2);s.proposal_schedule("typed");
    b.max_actions=16;auto bounded=s.search(e,b);REQUIRE(bounded.stats.pending_peak<=2);REQUIRE(bounded.stats.pruning);
    b.max_actions=0;auto zero=s.search(e,b);REQUIRE(zero.stats.actions_attempted==0);REQUIRE(zero.value==e);
    s.search_profile("legacy");REQUIRE_THROWS_AS(s.search(e,b),std::invalid_argument);
}
TEST_CASE("staged proposals partition the catalogue without eligibility algebra in the prefix", "[neural][proposals]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"stageX"),y=wolfsymb::symbol(c,"stageY");
    auto one=c->one();
    auto e=wolfsymb::add(c,{wolfsymb::pow_si(wolfsymb::add(x,y),3),
        wolfsymb::div(one,wolfsymb::add(x,one)),wolfsymb::div(one,wolfsymb::add(y,one))});
    Limits b;b.seconds=30;b.max_subsets=2;b.max_candidates=4;
    for(const std::string catalogue:{"v1","v2","v3"})for(const size_t bytes:{size_t(1),size_t(256u<<20)}) {
        b.catalogue=catalogue;Session full(bytes),stages(bytes);full.search_profile("audit-lazy");stages.search_profile("audit-lazy");
        auto expected=full.enumerate(e,b);
        std::pair<std::vector<NativeAction>,bool> prefix;
        { AlgebraProfile profile;prefix=stages.enumerate(e,b,false,{},"primitives");REQUIRE(profile.seconds==0); }
        REQUIRE_FALSE(prefix.first.empty());
        REQUIRE(stages.cache_info().at("proposal_entries")==0);
        auto rest=stages.enumerate(e,b,false,{},"remainder");
        auto keys=[&](const std::vector<NativeAction>& actions){std::set<std::string> ids;
            for(const auto& action:actions){REQUIRE(action.source==e);ids.insert(controller_action_id(action,e,b));}
            REQUIRE(ids.size()==actions.size());return ids;};
        auto want=keys(expected.first),got=keys(prefix.first),tail=keys(rest.first);
        for(const auto& id:tail)REQUIRE(got.insert(id).second);
        REQUIRE(got==want);REQUIRE((prefix.second && rest.second)==expected.second);
        auto warm=stages.enumerate(e,b,false,{},"remainder");REQUIRE(keys(warm.first)==tail);
        REQUIRE(warm.second==rest.second);
    }
    Session s;REQUIRE_THROWS_AS(s.enumerate(e,b,false,{},"unknown"),std::invalid_argument);
}
TEST_CASE("staged search attempts a prefix before resuming and reports unfinished enumeration", "[neural][proposals]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"stageSearchX");
    auto e=wolfsymb::sub(wolfsymb::pow_si(x,2),c->one());Limits b;b.seconds=30;b.catalogue="v3";
    b.max_actions=1;b.max_depth=1;b.max_candidates=64;
    Session s;s.search_profile("audit-lazy",512);s.proposal_schedule("staged");s.decision_trace(8192,1u<<20);
    auto one=s.search(e,b);REQUIRE(one.stats.actions_attempted==1);REQUIRE_FALSE(one.stats.enumeration_complete);
    REQUIRE_FALSE(one.complete);REQUIRE(one.stats.budget_limit=="max_actions");
    s.clear();b.max_actions=256;auto all=s.search(e,b);
    REQUIRE(all.stats.enumeration_complete);REQUIRE(all.stats.states_expanded==1);
    auto attempt=std::find_if(all.decision_events.begin(),all.decision_events.end(),[](const auto& e){return e.kind=="attempt";});
    auto resume=std::find_if(all.decision_events.begin(),all.decision_events.end(),[](const auto& e){return e.kind=="proposal_resume";});
    REQUIRE(attempt!=all.decision_events.end());REQUIRE(resume!=all.decision_events.end());REQUIRE(attempt<resume);
    REQUIRE(KernelBridge::equal(e,all.value));
    // A warm session can skip all cached primitive identities and still resume.
    auto warm=s.search(e,b);REQUIRE(warm.stats.enumeration_complete);REQUIRE(warm.stats.states_expanded==1);
    for(const std::string strategy:{"b0","b1","b3","b4"})REQUIRE_THROWS_AS(s.search(e,b,"leaf_count",strategy),std::invalid_argument);
    s.search_profile("legacy");REQUIRE_THROWS_AS(s.search(e,b),std::invalid_argument);
    REQUIRE_THROWS_AS(s.proposal_schedule("unknown"),std::invalid_argument);
    s.search_profile("audit-lazy");b.seconds=0;auto zero=s.search(e,b);
    REQUIRE(zero.stats.actions_attempted==0);REQUIRE(zero.value==e);REQUIRE_FALSE(zero.complete);
}
TEST_CASE("versioned Horner actions are bounded and exactly checked", "[neural]") {
    auto c=wolfsymb::Context::default_context();
    auto x=wolfsymb::symbol(c,"hornerX"),y=wolfsymb::symbol(c,"hornerY");
    auto one=c->one(),two=wolfsymb::integer(c,2),three=wolfsymb::integer(c,3);
    auto e=wolfsymb::add(c,{wolfsymb::pow_si(x,3),wolfsymb::mul(two,wolfsymb::pow_si(x,2)),
        wolfsymb::mul(three,x),wolfsymb::integer(c,4)});
    auto expected=wolfsymb::add(wolfsymb::mul(wolfsymb::add(wolfsymb::mul(wolfsymb::add(x,two),x),three),x),wolfsymb::integer(c,4));
    Session session;Limits b;b.catalogue="v3";b.seconds=30;
    NativeAction action{e,e,"horner",{},x,"",""};
    auto out=session.apply(e,action,b);
    REQUIRE(out==expected);REQUIRE(KernelBridge::equal(e,out));
    auto [actions,complete]=session.enumerate(e,b);
    REQUIRE(std::any_of(actions.begin(),actions.end(),[](const auto& a){return a.operation=="horner";}));
    b.catalogue="v2";REQUIRE_THROWS_AS(session.apply(e,action,b),std::invalid_argument);
    actions=session.enumerate(e,b).first;
    REQUIRE(std::none_of(actions.begin(),actions.end(),[](const auto& a){return a.operation=="horner";}));
    b.catalogue="v3";
    auto large=wolfsymb::pow_si(wolfsymb::add(x,one),8);
    NativeAction grow{large,large,"horner",{},x,"",""};
    b.max_terms=20;auto valid=session.apply(large,grow,b);
    b.max_terms=2;REQUIRE_THROWS(session.apply(large,grow,b));
    b.max_terms=20;REQUIRE(session.apply(large,grow,b)==valid);
    auto nonpoly=wolfsymb::add(x,wolfsymb::div(one,wolfsymb::add(x,one)));
    NativeAction bad{nonpoly,nonpoly,"horner",{},x,"",""};
    REQUIRE_THROWS(session.apply(nonpoly,bad,b));
    auto rational=wolfsymb::add(wolfsymb::div(wolfsymb::pow_si(x,2),wolfsymb::add(y,one)),wolfsymb::div(x,y));
    NativeAction fraction{rational,rational,"horner",{},x,"",""};
    REQUIRE(KernelBridge::equal(rational,session.apply(rational,fraction,b)));
    auto high_degree=wolfsymb::mul(wolfsymb::pow_si(x,3),wolfsymb::pow_si(wolfsymb::add(x,one),3));
    b.max_power=4;REQUIRE_FALSE(session.enumerate(high_degree,b).second);
    NativeAction degree{high_degree,high_degree,"horner",{},x,"",""};
    REQUIRE_THROWS(session.apply(high_degree,degree,b));
    b.max_power=6;REQUIRE(KernelBridge::equal(high_degree,session.apply(high_degree,degree,b)));
}
TEST_CASE("research pending scheduler defers siblings and respects bounds", "[neural]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"pendingX"),y=wolfsymb::symbol(c,"pendingY");
    auto one=c->one(),two=wolfsymb::integer(c,2);
    auto term=wolfsymb::add(x,one);
    auto e=wolfsymb::add(wolfsymb::mul(term,wolfsymb::add(x,two)),wolfsymb::mul(term,wolfsymb::add(y,two)));
    Limits b;b.seconds=30;b.catalogue="v2";b.max_actions=2;b.max_candidates=4;b.max_depth=4;
    Session s;s.search_profile("audit-lazy");NativeAction first{e,e,"expand",{},Expression(),"",""};
    auto expanded=s.apply(e,first,b);NativeAction second{expanded,expanded,"factor",{},Expression(),"",""};
    s.clear();s.pending_oracle({first,second});auto out=s.search(e,b);
    REQUIRE(out.trace.size()==2);REQUIRE(out.trace[0].action.operation=="expand");REQUIRE(out.trace[1].action.operation=="factor");
    REQUIRE(out.stats.actions_attempted==2);REQUIRE(out.stats.oracle_hits>=2);REQUIRE(KernelBridge::equal(e,out.value));
    s.pending_oracle({});s.search_profile("audit-lazy",64,2);auto bounded=s.search(e,b);
    REQUIRE(bounded.stats.pending_peak<=2);REQUIRE(bounded.stats.pending_discarded>0);REQUIRE_FALSE(bounded.complete);
    s.search_profile("audit-eager",0);auto zero=s.search(e,b);REQUIRE(zero.stats.actions_attempted==0);REQUIRE(zero.value==e);
    REQUIRE_THROWS_AS(s.search_profile("invalid"),std::invalid_argument);
}
TEST_CASE("periodic B2 exploration shares bounded queues and attempted-action budgets", "[neural][reserve]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"reserveX"),y=wolfsymb::symbol(c,"reserveY");
    auto e=wolfsymb::add(wolfsymb::pow_si(wolfsymb::add(x,y),3),wolfsymb::div(c->one(),wolfsymb::add(x,c->one())));
    auto model=std::make_shared<Controller>();model->width=0;model->dimension=413;
    model->input.assign(413*3,0);model->bias={0,-30,0};model->input[(384+3)*3]=1;model->validate();
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=24;b.max_candidates=4;b.max_subsets=4;b.max_depth=5;
    Session baseline;baseline.search_profile("audit-lazy",512);auto expected=baseline.search(e,b);
    Session session;session.search_profile("audit-lazy",512);session.install_controller(model);session.controller_schedule(false);
    session.baseline_reserve(1);auto all=session.search(e,b,"leaf_count","neural");
    REQUIRE(all.value==expected.value);REQUIRE(all.stats.actions_attempted==expected.stats.actions_attempted);
    REQUIRE(all.stats.identity_results==expected.stats.identity_results);
    REQUIRE(all.stats.distinct_children==expected.stats.distinct_children);
    REQUIRE(all.stats.baseline_reserved_actions==all.stats.actions_attempted);
    session.clear();session.baseline_reserve(4);auto quarter=session.search(e,b,"leaf_count","neural");
    REQUIRE(quarter.stats.baseline_reserved_actions==quarter.stats.actions_attempted/4);
    REQUIRE(KernelBridge::equal(e,quarter.value));
    session.search_profile("audit-lazy",512,2);auto bounded=session.search(e,b,"leaf_count","neural");
    REQUIRE(bounded.stats.pending_peak<=2);REQUIRE(bounded.stats.baseline_reserved_actions==bounded.stats.actions_attempted/4);
    session.clear();session.baseline_reserve(0);auto disabled=session.search(e,b,"leaf_count","neural");
    REQUIRE(disabled.stats.baseline_reserved_actions==0);
    session.baseline_reserve(4);b.max_actions=0;auto zero=session.search(e,b,"leaf_count","neural");
    REQUIRE(zero.stats.actions_attempted==0);REQUIRE(zero.stats.baseline_reserved_actions==0);
    REQUIRE_THROWS_AS(session.baseline_reserve(1025),std::invalid_argument);
    session.search_profile("legacy");REQUIRE_THROWS_AS(session.search(e,b,"leaf_count","neural"),std::invalid_argument);
}
TEST_CASE("hard-form checks reject rational sums and obey expired deadlines", "[neural]") {
    auto c=wolfsymb::Context::default_context();
    auto x=wolfsymb::symbol(c,"formX"), y=wolfsymb::symbol(c,"formY");
    auto one=c->one();
    auto sum=wolfsymb::add(wolfsymb::div(one,x),wolfsymb::div(one,y));
    {
        AlgebraProfile profile;
        REQUIRE_FALSE(KernelBridge::form_satisfied(sum,"common_denominator_factored"));
        REQUIRE(profile.seconds==0); // rejection performed no algebra
    }
    for (const auto& e:std::vector<Expression>{x,one,wolfsymb::add(x,y),
             wolfsymb::sub(wolfsymb::pow_si(x,2),one),sum,
             wolfsymb::div(wolfsymb::add(x,y),wolfsymb::mul(x,y))}) {
        REQUIRE(KernelBridge::form_satisfied(e,"common_denominator_factored")
                ==(e==wolfsymb::factor(wolfsymb::together(e))));
    }
    auto reducible=wolfsymb::sub(wolfsymb::pow_si(x,2),one);
    for (const std::string strategy:{"b0","b1","b2","b3","b4"}) {
        Session session; Limits b; b.seconds=0;
        auto result=session.search(reducible,b,"leaf_count",strategy,"common_denominator_factored");
        REQUIRE(result.value==reducible);
        REQUIRE_FALSE(result.goal_satisfied);
        REQUIRE_FALSE(result.complete);
        REQUIRE(result.stats.budget_limit=="wall_time");
        // The failure is not a cached assertion that the form is impossible.
        b.seconds=30;
        auto retry=session.search(reducible,b,"leaf_count",strategy,"common_denominator_factored");
        REQUIRE(retry.goal_satisfied==(strategy!="b0"));
    }
}

TEST_CASE("native search owns nodes and obeys action budgets", "[neural]") {
    auto c=wolfsymb::Context::default_context();
    auto x=wolfsymb::symbol(c,"nativeX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),wolfsymb::integer(c,1)),wolfsymb::sub(x,wolfsymb::integer(c,1)));
    Session session; Limits b; b.seconds=10; b.max_actions=32;
    auto r=session.search(e,b);
    REQUIRE(r.value==wolfsymb::add(x,wolfsymb::integer(c,1)));
    REQUIRE(!r.trace.empty());
    auto before=session.cache_info();
    (void)session.search(e,b);
    REQUIRE(session.cache_info().at("traversals")==before.at("traversals"));
    b.seconds=0;
    REQUIRE(session.search(e,b).value==e);
    session.clear(); REQUIRE(session.cache_info().at("snapshots")==0);
}

TEST_CASE("native catalogue, cache eviction, retry and graph limits", "[neural]") {
    auto c=wolfsymb::Context::default_context();
    auto x=wolfsymb::symbol(c,"cacheX"), y=wolfsymb::symbol(c,"cacheY");
    auto e=wolfsymb::pow_si(wolfsymb::add(x,y),4);
    auto z=wolfsymb::symbol(c,"contentZ"), w=wolfsymb::symbol(c,"contentW");
    auto polynomial=wolfsymb::add(x,y);
    auto source=wolfsymb::add(c,{wolfsymb::mul(c,{wolfsymb::integer(c,2),polynomial,z}),
                                wolfsymb::mul(c,{wolfsymb::integer(c,4),polynomial,w})});
    auto expected=wolfsymb::mul(wolfsymb::integer(c,2),wolfsymb::add(c,{wolfsymb::mul(polynomial,z),
                    wolfsymb::mul(c,{wolfsymb::integer(c,2),polynomial,w})}));
    REQUIRE(KernelBridge::content_only(source)==expected);
    REQUIRE(KernelBridge::content_only(wolfsymb::add(wolfsymb::mul(polynomial,z),wolfsymb::mul(polynomial,w)))
            ==wolfsymb::add(wolfsymb::mul(polynomial,z),wolfsymb::mul(polynomial,w)));
    Session session(4096); Limits b; b.seconds=30; b.catalogue="v2";
    auto [actions,complete]=session.enumerate(e,b);
    REQUIRE(!actions.empty());
    NativeAction action{e,e,"expand",{},Expression(),"",""};
    Limits tight=b; tight.max_terms=1;
    REQUIRE_THROWS(session.apply(e,action,tight));
    auto expanded=session.apply(e,action,b);
    REQUIRE(KernelBridge::equal(e,expanded));
    REQUIRE(session.cache_info().at("bytes_estimate")<=4096);
    b.max_candidates=-1;
    REQUIRE_THROWS_AS(session.enumerate(e,b),std::invalid_argument);
    REQUIRE_THROWS_AS(session.search(e,b,"leaf_count","b3"),std::invalid_argument);
    b.max_candidates=64; b.seconds=0;
    auto graph=session.graph(e,b);
    REQUIRE(graph.timing_dependent);
    REQUIRE(graph.edges.empty());
    REQUIRE_FALSE(graph.complete);
}

TEST_CASE("native shared sessions retain expressions across concurrent calls", "[neural]") {
    auto c=wolfsymb::Context::default_context();
    auto x=wolfsymb::symbol(c,"threadX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),wolfsymb::integer(c,1)),wolfsymb::sub(x,wolfsymb::integer(c,1)));
    Session session(8192); Limits b; b.seconds=30; b.max_actions=32;
    std::vector<std::future<Expression>> futures;
    for (int i=0;i<8;++i) futures.push_back(std::async(std::launch::async,[&] { return session.search(e,b).value; }));
    for (auto& result:futures) REQUIRE(result.get()==wolfsymb::add(x,wolfsymb::integer(c,1)));
    REQUIRE(session.cache_info().at("bytes_estimate")<=8192);
}

TEST_CASE("guided gardens reuse bounded proposals and check local rewrites", "[neural]") {
    auto c=wolfsymb::Context::default_context();
    auto x=wolfsymb::symbol(c,"guidedX"),y=wolfsymb::symbol(c,"guidedY");
    auto e=wolfsymb::pow_si(wolfsymb::add(x,y),4);
    Session session; Limits b; b.seconds=30; b.catalogue="v2";
    b.max_candidates=2; b.max_subsets=8; b.max_actions=128; b.max_depth=12;
    auto graph=session.graph(e,b,30,"best_first");
    REQUIRE_FALSE(graph.timing_dependent);
    REQUIRE(graph.nodes.size()<=30);
    REQUIRE_FALSE(graph.edges.empty());
    for (const auto& edge:graph.edges)
        REQUIRE(KernelBridge::equal(graph.nodes[edge.source],graph.nodes[edge.target]));
    REQUIRE(session.cache_info().at("proposal_entries")>0);
    REQUIRE(session.cache_info().at("bytes_estimate")<=session.cache_info().at("max_bytes"));
    REQUIRE_THROWS_AS(session.graph(e,b,30,"invalid"),std::invalid_argument);
    session.clear(); REQUIRE(session.cache_info().at("proposal_entries")==0);
    b.seconds=0;
    REQUIRE(session.graph(e,b,30,"best_first").timing_dependent);
}

TEST_CASE("algebra accounting excludes metadata and checker and unwinds failures", "[neural]") {
    auto c=wolfsymb::Context::default_context();
    auto x=wolfsymb::symbol(c,"timingX");
    auto e=wolfsymb::pow_si(wolfsymb::add(x,wolfsymb::integer(c,1)),3);
    REQUIRE(AlgebraProfile::active==nullptr);
    {
        AlgebraProfile profile;
        auto expanded=KernelBridge::transform(e,"expand",{},Expression(),"","",100);
        REQUIRE(profile.seconds>0);
        REQUIRE(profile.depth==0);
        auto before=profile.seconds;
        (void)KernelBridge::digest(e); (void)KernelBridge::statistics(e);
        REQUIRE(KernelBridge::equal(e,expanded));
        REQUIRE(profile.seconds==before);
        REQUIRE_THROWS(KernelBridge::transform(e,"num",{},Expression(),"invalid","",100));
        REQUIRE(profile.depth==0);
        REQUIRE(profile.seconds>=before);
        before=profile.seconds;
        auto other=std::async(std::launch::async,[&] {
            bool isolated=AlgebraProfile::active==nullptr;
            Session session; Limits b; b.seconds=30; b.max_actions=16;
            auto result=session.search(e,b,"leaf_count","b3");
            return isolated && result.stats.kernel_seconds>0 && AlgebraProfile::active==nullptr;
        });
        REQUIRE(other.get());
        REQUIRE(profile.seconds==before);
    }
    REQUIRE(AlgebraProfile::active==nullptr);
}

TEST_CASE("arithmetic controller is native-only, checked and bounded", "[neural][controller]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"controllerX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),c->one()),wolfsymb::sub(x,c->one()));
    auto model=std::make_shared<Controller>();model->width=32;model->input.assign(controller_dimension*32,0);
    model->bias.assign(32,0);model->output.assign(32*3,0);model->output_bias={1,-10,0};model->validate();
    Session session(65536);session.install_controller(model);session.controller_schedule(false);
    Limits b;b.seconds=10;b.catalogue="v2";b.max_actions=24;b.max_candidates=1;b.max_subsets=2;
    int snapshots=0;
    session.set_incumbent_sink([&](const NativeResult& event){
        ++snapshots;REQUIRE(KernelBridge::equal(e,event.value));REQUIRE_FALSE(event.trace.empty());REQUIRE_FALSE(event.complete);
    });
    auto result=session.search(e,b,"leaf_count","neural","");
    REQUIRE(result.value==wolfsymb::add(x,c->one()));REQUIRE(result.stats.network_seconds>0);
    REQUIRE(snapshots>0);REQUIRE(session.cache_info().at("controller_feature_entries")<=2);
    session.clear();REQUIRE(session.cache_info().at("controller_feature_entries")==0);
    session.clear_controller();REQUIRE_THROWS(session.search(e,b,"leaf_count","neural",""));
}

TEST_CASE("arithmetic features perform no algebra and reject invalid models", "[neural][controller]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"featureX"),y=wolfsymb::symbol(c,"featureY");
    auto square=wolfsymb::add(c,{wolfsymb::mul(wolfsymb::integer(c,4),wolfsymb::pow_si(x,2)),
        wolfsymb::mul(c,{wolfsymb::integer(c,12),x,y}),wolfsymb::mul(wolfsymb::integer(c,9),wolfsymb::pow_si(y,2))});
    auto perturbed=wolfsymb::add(square,wolfsymb::pow_si(x,2));Limits b;
    AlgebraProfile profile;
    auto first=controller_features(square,{{square,square,"factor",{},Expression(),"",""}},b);
    auto second=controller_features(perturbed,{{perturbed,perturbed,"factor",{},Expression(),"",""}},b);
    REQUIRE(first!=second);REQUIRE(profile.seconds==0);
    Controller invalid;REQUIRE_THROWS(invalid.validate());
    Controller linear;linear.input.assign(controller_dimension*3,std::numeric_limits<float>::max());linear.bias.assign(3,0);linear.validate();
    ControllerFeatures all;all.fill(1);REQUIRE_THROWS(linear.predict(all));
}

TEST_CASE("typed conditional inference and parent adapter need no Python", "[neural][controller][parent]") {
    Controller model;model.dimension=413;model.input.assign(413*3,0);model.bias={0,-20,0};
    model.policy_op.assign(393*11,0);model.policy_inner.assign(393*6,0);model.policy_coeff.assign(393*3,0);
    model.policy_op[392*11+10]=2;model.validate();ControllerFeatures f{};f[411]=f[412]=1;
    REQUIRE(model.predict(f)[0]==2);model.policy_coeff.pop_back();REQUIRE_THROWS(model.validate());
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"adapterX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),c->one()),wolfsymb::sub(x,c->one()));
    Limits b;b.catalogue="v3";b.seconds=10;b.max_actions=32;b.max_candidates=2;
    Session reference,parent;auto a=reference.search(e,b),p=parent.parent_search(e,b);
    REQUIRE(a.value==p.value);REQUIRE(a.trace.size()==p.trace.size());REQUIRE(a.stats.actions_attempted==p.stats.actions_attempted);
    b.seconds=0;REQUIRE(parent.parent_search(e,b).trace.empty());
    REQUIRE(KernelBridge::domain_implied(wolfsymb::pow_si(wolfsymb::sub(wolfsymb::pow_si(x,2),c->one()),-1),wolfsymb::pow_si(wolfsymb::sub(x,c->one()),-1)));
    REQUIRE_FALSE(KernelBridge::domain_implied(x,wolfsymb::pow_si(x,-1)));
}

TEST_CASE("bounded optional decision traces preserve fixed-work search", "[neural][telemetry]") {
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"traceX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),c->one()),wolfsymb::sub(x,c->one()));
    Limits b;b.seconds=30;b.catalogue="v3";b.max_actions=24;b.max_candidates=4;b.max_subsets=4;
    Session base,traced;base.search_profile("audit-lazy",512);traced.search_profile("audit-lazy",512);
    traced.decision_trace(10000,1u<<20,true);
    auto expected=base.search(e,b),actual=traced.search(e,b);
    REQUIRE(actual.value==expected.value);REQUIRE(actual.trace.size()==expected.trace.size());
    REQUIRE(actual.stats.actions_attempted==expected.stats.actions_attempted);
    REQUIRE(actual.stats.distinct_children==expected.stats.distinct_children);
    REQUIRE(expected.decision_events.empty());REQUIRE_FALSE(expected.decision_tracing);
    REQUIRE(actual.decision_tracing);REQUIRE(actual.decision_bytes<=(1u<<20));
    REQUIRE(actual.decision_omitted==0);REQUIRE_FALSE(actual.decision_events.empty());
    bool state=false,attempt=false;double elapsed=0;
    for(const auto& event:actual.decision_events){
        REQUIRE(event.elapsed>=elapsed);elapsed=event.elapsed;
        if(event.kind=="expand"){REQUIRE_FALSE(event.state_cbor.empty());state=true;}
        if(event.kind=="attempt"){REQUIRE(event.action.size()==64);REQUIRE(event.target.size()==64);attempt=true;}
    }
    REQUIRE(state);REQUIRE(attempt);
    traced.clear();traced.decision_trace(2,4096,true);auto bounded=traced.search(e,b);
    REQUIRE(bounded.decision_events.size()<=2);REQUIRE(bounded.decision_bytes<=4096);REQUIRE(bounded.decision_omitted>0);
    traced.decision_trace(0,0);auto disabled=traced.search(e,b);REQUIRE(disabled.decision_events.empty());
    REQUIRE_THROWS_AS(traced.decision_trace(0,1),std::invalid_argument);
    REQUIRE_THROWS_AS(traced.decision_trace(100001,100),std::invalid_argument);
}

TEST_CASE("joint scheduler has bounded native inference and consistent objective units", "[neural][scheduler]") {
    auto model=std::make_shared<Scheduler>(std::vector<float>(414*2,0),std::vector<float>{1,.125},
        std::vector<float>(394*11*2,0),std::vector<float>(394*6*2,0),std::vector<float>(394*3*2,0));
    model->op[(393*11+10)*2]=2;
    ControllerFeatures f{};f[412]=1;
    REQUIRE(model->predict(f,1)[0]==1.25f);REQUIRE(model->predict(f,8)[0]==3.f);
    REQUIRE_THROWS(model->predict(f,0));REQUIRE_THROWS(model->predict(f,9));
    f[0]=std::numeric_limits<float>::infinity();REQUIRE_THROWS(model->predict(f,2));
    REQUIRE(std::abs(scheduler_score(2,3,{.58f,.25f},8,-30,1)-1.21)<1e-6);
    REQUIRE(std::abs(scheduler_score(2,3,{.55f,.625f},8,-30,1)-1.18)<1e-6);
    REQUIRE(std::abs(scheduler_score(1,0,{1.5f,.125f},1,-30,1)-1.51)<1e-6);
    REQUIRE_THROWS(scheduler_score(1,0,{1,1},0,-30,1));
    REQUIRE_THROWS(scheduler_score(1,0,{1,1},1,-30,0));
    model->coeff.pop_back();REQUIRE_THROWS(model->validate());
}

TEST_CASE("joint scheduler control preserves fixed-work legacy and B2 behavior", "[neural][scheduler]") {
    auto controller=std::make_shared<Controller>();controller->dimension=413;controller->input.assign(413*3,0);controller->bias={.5,-30,0};
    auto sidecar=std::make_shared<Scheduler>(std::vector<float>(414*2,0),std::vector<float>{.5,.25},
        std::vector<float>(394*11*2,0),std::vector<float>(394*6*2,0),std::vector<float>(394*3*2,0));
    Session reference,matched,decomposed;
    REQUIRE_THROWS(matched.install_scheduler(sidecar));
    for(auto* s:{&reference,&matched,&decomposed}){s->search_profile("audit-lazy");s->install_controller(controller);s->controller_schedule(false);s->baseline_reserve(4);}
    matched.install_scheduler(sidecar,"legacy");decomposed.install_scheduler(sidecar,"decomposed");
    REQUIRE_THROWS(decomposed.install_scheduler(sidecar,"invalid"));
    auto c=wolfsymb::Context::default_context();auto x=wolfsymb::symbol(c,"jointX");
    auto e=wolfsymb::div(wolfsymb::sub(wolfsymb::pow_si(x,2),c->one()),wolfsymb::sub(x,c->one()));
    Limits b;b.catalogue="v3";b.seconds=30;b.max_actions=24;b.max_candidates=4;
    auto a=reference.search(e,b,"leaf_count","neural"),m=matched.search(e,b,"leaf_count","neural");
    REQUIRE(a.value==m.value);REQUIRE(a.trace.size()==m.trace.size());
    REQUIRE(a.stats.actions_attempted==m.stats.actions_attempted);REQUIRE(a.stats.distinct_children==m.stats.distinct_children);
    for(size_t i=0;i<a.trace.size();++i)REQUIRE(controller_action_id(a.trace[i].action,e,b)==controller_action_id(m.trace[i].action,e,b));
    auto d=decomposed.search(e,b,"leaf_count","neural");REQUIRE(KernelBridge::equal(e,d.value));
    REQUIRE(d.stats.baseline_reserved_actions==d.stats.actions_attempted/4);
    REQUIRE_THROWS(decomposed.search(e,b,"dag_size","neural"));
    decomposed.search_profile("legacy");REQUIRE_THROWS(decomposed.search(e,b,"leaf_count","neural"));
    // Replacing the policy invalidates its sidecar association.
    decomposed.install_controller(controller);decomposed.baseline_reserve(0);REQUIRE_NOTHROW(decomposed.search(e,b,"leaf_count","neural"));
    decomposed.clear_controller();REQUIRE_THROWS(decomposed.install_scheduler(sidecar));
    REQUIRE(KernelBridge::equal(e,decomposed.search(e,b,"leaf_count","b2").value));
}
