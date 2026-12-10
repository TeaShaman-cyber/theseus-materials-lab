
Tensor pooling_fixture()
{
    xt::xarray<float> input = {{-4.f, -2.f}, {-3.f, -1.f}};
    input.reshape({1, 1, 2, 2});
    return xt::cast<std::bfloat16_t>(input);
}

void check_pooling_result(DLManagedTensorVersioned *result, size_t side, std::vector<float> const &expected)
{
    REQUIRE(result != nullptr);
    Tensor actual = dltensor_to_tensor_view(result);
    result->deleter(result);
    REQUIRE(actual.dimension() == 4);
    REQUIRE(actual.shape()[0] == 1);
    REQUIRE(actual.shape()[1] == 1);
    REQUIRE(actual.shape()[2] == side);
    REQUIRE(actual.shape()[3] == side);
    REQUIRE(actual.size() == expected.size());
    size_t i = 0;
    for (auto v : actual)
    {
        REQUIRE(static_cast<float>(v) == expected[i]);
        ++i;
    }
}

TEST_CASE("maxpool negative padded windows")
{
    Tensor features = pooling_fixture();
    auto input = xarray_to_dltensor(features);
    auto result = q_ai::maxpool2d_fprop(0, &input, 2, 2, 1, 1);
    input.deleter(&input);
    check_pooling_result(result, 3, {-4, -2, -2, -3, -1, -1, -3, -1, -1});
    REQUIRE(q_generic::release_npu(0) == 0);
}

TEST_CASE("avgpool padding divisor")
{
    Tensor features = pooling_fixture();
    auto input = xarray_to_dltensor(features);
    auto included = q_ai::avgpool2d_fprop(0, &input, 2, 2, 1, 1, true);
    auto excluded = q_ai::avgpool2d_fprop(0, &input, 2, 2, 1, 1, false);
    input.deleter(&input);
    check_pooling_result(included, 3, {-1, -1.5, -0.5, -1.75, -2.5, -0.75, -0.75, -1, -0.25});
    check_pooling_result(excluded, 3, {-4, -3, -2, -3.5, -2.5, -1.5, -3, -2, -1});
    REQUIRE(q_generic::release_npu(0) == 0);
}

TEST_CASE("adaptive maxpool numerical")
{
    Tensor features = pooling_fixture();
    auto input = xarray_to_dltensor(features);
    auto result = q_ai::adaptive_maxpool2d_fprop(0, &input, 1, 1);
    input.deleter(&input);
    check_pooling_result(result, 1, {-1});
    REQUIRE(q_generic::release_npu(0) == 0);
}

TEST_CASE("adaptive avgpool numerical")
{
    Tensor features = pooling_fixture();
    auto input = xarray_to_dltensor(features);
    auto result = q_ai::adaptive_avgpool2d_fprop(0, &input, 1, 1);
    input.deleter(&input);
    check_pooling_result(result, 1, {-2.5});
    REQUIRE(q_generic::release_npu(0) == 0);
}
