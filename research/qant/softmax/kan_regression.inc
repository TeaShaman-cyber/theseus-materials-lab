
TEST_CASE("KAN FP32 accumulation")
{
    Tensor features = xt::cast<std::bfloat16_t>(xt::zeros<float>({2, 128}));
    Tensor phis = xt::cast<std::bfloat16_t>(xt::zeros<float>({2, 128, 4}));
    Tensor amplitudes = xt::cast<std::bfloat16_t>(xt::ones<float>({2, 128, 4}));
    Tensor ks = xt::cast<std::bfloat16_t>(xt::ones<float>({4}));

    auto x = xarray_to_dltensor(features);
    auto p = xarray_to_dltensor(phis);
    auto a = xarray_to_dltensor(amplitudes);
    auto k = xarray_to_dltensor(ks);
    auto result = q_ai::calc_kan_layer_fprop(0, &x, &p, &a, &k);
    x.deleter(&x);
    p.deleter(&p);
    a.deleter(&a);
    k.deleter(&k);
    REQUIRE(result != nullptr);

    Tensor actual = dltensor_to_tensor_view(result);
    result->deleter(result);
    REQUIRE(q_generic::release_npu(0) == 0);
    REQUIRE(actual.dimension() == 2);
    REQUIRE(actual.shape()[0] == 2);
    REQUIRE(actual.shape()[1] == 2);
    for (auto v : actual)
    {
        REQUIRE(static_cast<float>(v) == 512.0f);
    }
}
