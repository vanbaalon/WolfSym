#include <catch2/catch_test_macros.hpp>
#include <atomic>
#include <thread>
#include "expr/expr.hpp"

using namespace wolfsymb;

TEST_CASE("numeric stack probes preserve canonical nodes and hashes", "[ir][number]") {
    ContextSettings settings; settings.conventions["number-probe"]="identity";
    Context* ctx=Context::get(settings);
    size_t before=ctx->live_nodes();
    {
        for(long i=-73;i<=73;++i) {
            Num value=Num(i,17)+Num::imaginary_unit()*Num(i+1,13);
            Expr generic=ctx->intern(std::make_unique<NumberNode>(value));
            Expr fast=number(ctx,value);
            REQUIRE(generic.get()==fast.get());
            REQUIRE(generic.hash()==fast.hash());
            REQUIRE(num_of(fast)==value);
        }
        auto huge=Num::from_string("12345678901234567890123456789012345678901234567890");
        REQUIRE(number(ctx,huge)==ctx->intern(std::make_unique<NumberNode>(huge)));
        REQUIRE(number(ctx,Num(0))==ctx->zero());
    }
    REQUIRE(ctx->live_nodes()==before);
}

TEST_CASE("numeric stack lookup races safely with destruction", "[ir][number][threads]") {
    ContextSettings settings;settings.conventions["number-probe"]="concurrent";
    Context* ctx=Context::get(settings);
    size_t before=ctx->live_nodes();std::atomic<bool> ok=true;
    std::vector<std::thread> threads;
    for(int t=0;t<8;++t)threads.emplace_back([&,t]{
        for(int j=0;j<10000;++j){
            Num value((j+t)%97-48,101);
            auto a=number(ctx,value);
            auto b=ctx->intern(std::make_unique<NumberNode>(value));
            if(a!=b || num_of(a)!=value)ok=false;
        }
    });
    for(auto& thread:threads)thread.join();
    REQUIRE(ok.load());
    REQUIRE(ctx->live_nodes()==before);
}

TEST_CASE("integer atom index survives collision clusters and deletions", "[ir][number]") {
    IntegerInternTable table;
    Node a(Kind::Symbol), b(Kind::Symbol);
    std::unordered_map<int64_t,const Node*> expected;
    uint64_t state=9817;
    for(int i=0;i<50000;++i) {
        state=mix64(state);int64_t key=int64_t(state%4096)-2048;
        auto found=expected.find(key);
        if(found==expected.end()) {
            const Node* node=(state&8192)?&a:&b;
            table.insert(key,node);expected[key]=node;
        } else {
            REQUIRE_FALSE(table.erase(key,found->second==&a?&b:&a));
            REQUIRE(table.erase(key,found->second));expected.erase(found);
        }
        REQUIRE(table.size()==expected.size());
        if(i%1000==0)for(int64_t k=-2048;k<2048;++k) {
            auto it=expected.find(k);
            REQUIRE(table.find(k)==(it==expected.end()?nullptr:it->second));
        }
    }
    for(const auto& [key,node]:expected)REQUIRE(table.erase(key,node));
    REQUIRE(table.size()==0);
}

TEST_CASE("machine integer nodes are canonical and released under contention", "[ir][number][threads]") {
    ContextSettings settings;settings.conventions["number-probe"]="integer-concurrent";
    Context* ctx=Context::get(settings);
    size_t before=ctx->live_nodes();std::atomic<bool> ok=true;
    std::vector<std::thread> threads;
    for(int t=0;t<8;++t)threads.emplace_back([&,t]{
        for(int j=0;j<10000;++j){
            Num value((j*13+t)%4096-2048);
            auto a=number(ctx,value);
            auto b=ctx->intern(std::make_unique<NumberNode>(value));
            if(a!=b || num_of(a)!=value)ok=false;
        }
    });
    for(auto& thread:threads)thread.join();
    REQUIRE(ok.load());REQUIRE(ctx->live_nodes()==before);
}
