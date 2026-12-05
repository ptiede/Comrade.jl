using Distributions

@testset "ImgNormalData" begin
    # Load test data to get a working model
    _, vis, amp, lcamp, cphase = load_data()

    # Create a simple image grid
    g = spatialgrid(μas2rad(150.0), μas2rad(150.0), 32, 32)
    skym = SkyModel(test_model, test_prior(), g)

    # Create a base posterior to sample from
    base_post = VLBIPosterior(vis; sky = skym)

    # Test with a simple reduction function (total flux density)
    @testset "Total Flux Measurement" begin
        # Create reduction function for total flux density
        reduction = Comrade.fluxdensity

        # Get a sample image to create mock measurement
        x0 = prior_sample(base_post)
        m0 = skymodel(base_post, x0)
        img0 = intensitymap(m0, g)

        # Create mock measurement with noise
        true_flux = Comrade.fluxdensity(img0)
        measurement = [true_flux]
        noise = [0.1]

        # Create ImgNormalData object
        imgdata = ImgNormalData(reduction, measurement, noise)

        # Test that fields are correctly stored
        @test imgdata.reduction === reduction
        @test imgdata.measurement == measurement
        @test imgdata.noise == noise

        # Create likelihood from the image data
        ℓ = Comrade.makelikelihood(imgdata)

        # Test that we can evaluate the likelihood
        @test ℓ isa Comrade.ConditionedLikelihood

        # Test likelihood evaluation with the image
        lp = logdensityof(ℓ, img0)
        @test lp isa Real
        @test isfinite(lp)

        # Test that likelihood is higher when image flux density matches measurement
        # Create image with exact flux density
        img_exact = img0 .* (measurement[1] / Comrade.fluxdensity(img0))
        lp_exact = logdensityof(ℓ, img_exact)

        # The exact match should have higher likelihood
        @test lp_exact >= lp
    end

    @testset "Centroid Measurement" begin
        # Create reduction function for centroid
        reduction = img -> begin
            cx, cy = centroid(img)
            return [cx, cy]
        end

        # Get a sample image
        x0 = prior_sample(base_post)
        m0 = skymodel(base_post, x0)
        img0 = intensitymap(m0, g)

        # Create mock measurement
        cx0, cy0 = centroid(img0)
        measurement = [cx0, cy0]
        noise = [μas2rad(5.0), μas2rad(5.0)]

        # Create ImgNormalData object
        imgdata = ImgNormalData(reduction, measurement, noise)

        # Create likelihood
        ℓ = Comrade.makelikelihood(imgdata)

        # Test likelihood evaluation
        lp = logdensityof(ℓ, img0)
        @test lp isa Real
        @test isfinite(lp)

        # Test with a different image
        x1 = prior_sample(base_post)
        m1 = skymodel(base_post, x1)
        img1 = intensitymap(m1, g)
        lp1 = logdensityof(ℓ, img1)
        @test lp1 isa Real
        @test isfinite(lp1)
    end

    @testset "Multiple Measurements" begin
        # Create reduction function that returns multiple quantities
        reduction = img -> begin
            f = Comrade.fluxdensity(img)
            cx, cy = centroid(img)
            return [f, cx, cy]
        end

        # Get a sample image
        x0 = prior_sample(base_post)
        m0 = skymodel(base_post, x0)
        img0 = intensitymap(m0, g)

        # Create mock measurements
        f0 = Comrade.fluxdensity(img0)
        cx0, cy0 = centroid(img0)
        measurement = [f0, cx0, cy0]
        noise = [0.1, μas2rad(5.0), μas2rad(5.0)]

        # Create ImgNormalData object
        imgdata = ImgNormalData(reduction, measurement, noise)

        # Create likelihood
        ℓ = Comrade.makelikelihood(imgdata)

        # Test likelihood evaluation
        lp = logdensityof(ℓ, img0)
        @test lp isa Real
        @test isfinite(lp)

        # Test that the likelihood is composed correctly
        # The reduction should return a vector
        red_result = reduction(img0)
        @test length(red_result) == 3
        @test red_result[1] ≈ f0
        @test red_result[2] ≈ cx0
        @test red_result[3] ≈ cy0
    end

    @testset "Combining ImgNormalData with VLBI data" begin
        # Create image measurement data
        reduction = Comrade.fluxdensity
        measurement = [1.0]
        noise = [0.1]
        imgdata = ImgNormalData(reduction, measurement, noise)

        # Create posterior with both VLBI and image data
        post = VLBIPosterior(vis, imgdata; sky = skym)

        # Test that we can evaluate the posterior
        x_prior = prior_sample(post)
        lp_post = logdensityof(post, x_prior)
        @test lp_post isa Real
        @test isfinite(lp_post)

        # Test dataproducts
        dp = dataproducts(post)
        @test dp isa Tuple
        @test only(dp) isa VisTable
        @test count(>(0), parent(weight(only(dp)))) == length(vis)
    end

    @testset "ImgNormal ContinuousImage" begin
        imgdata = ImgNormalData(centroid, [0.0, 0.0], [1.0e-12, 1.0e-12])
        g = spatialgrid(μas2rad(150.0), μas2rad(150.0), 32, 32)
        skym = SkyModel(testimg, testimg_prior(g), g)

        post = VLBIPosterior(vis, imgdata; sky = skym)
        x_prior = prior_sample(post)
        @inferred logdensityof(post, x_prior)

        skym = SkyModel(testimg_add, testimg_add_prior(g), g)
        post = VLBIPosterior(vis, imgdata; sky = skym)
        x_prior = prior_sample(post)
        @inferred logdensityof(post, x_prior)
    end

    @testset "the image is the whole sky model" begin
        g = spatialgrid(μas2rad(150.0), μas2rad(150.0), 32, 32)
        fd = ImgNormalData(fluxdensity, 1.0, 0.1)
        gauss(θ) = θ.fg * stretched(Gaussian(), μas2rad(20.0), μas2rad(20.0))
        cimg(θ, grid) = ContinuousImage(
            (1 - θ.fg) .* to_simplex(CenteredLR(), θ.σimg .* θ.c.params), grid, BSplinePulse{3}()
        )
        skies = (
            image_first = (θ, grid, _) -> cimg(θ, grid) + gauss(θ),
            image_last = (θ, grid, _) -> gauss(θ) + cimg(θ, grid),
            two_images = (θ, grid, _) -> cimg(θ, grid) + cimg(θ, grid),
        )
        for (name, f) in pairs(skies)
            post = VLBIPosterior(vis, fd; sky = SkyModel(f, testimg_add_prior(g), g))
            x = prior_sample(post)
            img, _ = Comrade.forward_model(post, x)
            # The first image contributes its pixels; the other term is evaluated on the grid.
            other = name === :two_images ? cimg(x.sky, g) : gauss(x.sky)
            expected = (1 - x.sky.fg) + fluxdensity(intensitymap(other, g))
            @test fluxdensity(img) ≈ expected
            @test isfinite(logdensityof(post, x))
        end

        m = stretched(Gaussian(), μas2rad(20.0), μas2rad(20.0))
        post = VLBIPosterior(vis, fd; sky = FixedSkyModel(m, g))
        x = prior_sample(post)
        img, _ = Comrade.forward_model(post, x)
        @test parent(img) ≈ parent(intensitymap(m, g))
        @test isfinite(logdensityof(post, x))

        # The components of a MultiSkyModel keep their own grids, so the reduction gets each image.
        fdm = ImgNormalData(imgs -> fluxdensity(imgs.core) + fluxdensity(imgs.far), 1.0, 0.1)
        sky = MultiSkyModel((core = SkyModel(testimg, testimg_prior(g), g), far = FixedSkyModel(m, g)))
        post = VLBIPosterior(vis, fdm; sky)
        x = prior_sample(post)
        imgs, _ = Comrade.forward_model(post, x)
        @test keys(imgs) == (:core, :far)
        @test fluxdensity(imgs.far) ≈ fluxdensity(intensitymap(m, g))
        @test isfinite(logdensityof(post, x))
    end
end
