
TEST_CASE("softmax finite common shift")
{
    xt::xarray<float> input = {{0.f, 0.f}, {100.f, 100.f}, {-100.f, -100.f}};
    Tensor features = xt::cast<std::bfloat16_t>(input);
    auto features_dltensor = xarray_to_dltensor(features);
    auto result = q_ai::softmax_fprop(0, &features_dltensor);
    features_dltensor.deleter(&features_dltensor);
    REQUIRE(result != nullptr);
    Tensor actual = dltensor_to_tensor_view(result);
    // Materialize the values before releasing SDK-owned storage.
    std::vector<float> values;
    for (auto v : actual) values.push_back(static_cast<float>(v));
    result->deleter(result);
    REQUIRE(values.size() == 6);
    for (float v : values) REQUIRE(v == 0.5f);
}
