.presentation_fixture <- function() {
  set.seed(705)
  x <- rnorm(60); y <- .6*x+rnorm(60,sd=.6)
  d <- data.frame(x1=x+rnorm(60,sd=.2),x2=x+rnorm(60,sd=.2),y1=y+rnorm(60,sd=.2),y2=y+rnorm(60,sd=.2))
  m <- pls_model(pls_measurement(pls_reflective("X",c("x1","x2")),pls_reflective("Y",c("y1","y2"))),pls_structural(pls_path("X","Y")))
  pls_fit(m,d,engine="native")
}

test_that("progressive stages preserve fitted estimates and reveal measurement first", {
  skip_if_not_installed("ggplot2"); f <- .presentation_fixture()
  before <- serialize(f,NULL); a <- pls_present_model(f,lang="pt")
  expect_identical(names(a$plots),c("constructs","measurement","structural"))
  expect_equal(a$layout$paths$estimate,f$native$paths$estimate)
  expect_identical(serialize(f,NULL),before)
  expect_false(grepl("x1",a$stages$alt[1],fixed=TRUE))
  expect_true(grepl("x1",a$stages$alt[2],fixed=TRUE))
  expect_equal(vapply(a$plots,function(g) length(g$layers),integer(1)),c(constructs=1L,measurement=4L,structural=6L))
  expect_true(all(vapply(a$plots,function(g) inherits(g,"ggplot"),logical(1))))
  expect_identical(a$plots[[1]]$coordinates$limits,a$plots[[3]]$coordinates$limits)
})

test_that("matching bootstrap adds only a final uncertainty stage", {
  skip_if_not_installed("ggplot2"); f <- .presentation_fixture(); b <- pls_bootstrap(f,R=49,seed=6)
  a <- pls_present_model(f,boot=b); z <- pls_present_model(f)
  expect_identical(names(a$plots),c(names(z$plots),"uncertainty"))
  expect_equal(a$layout$paths$estimate,z$layout$paths$estimate)
  expect_equal(a$layout$paths$conf_low,pls_publication_table(f,"paths",boot=b)$conf_low)
  expect_equal(a$plots[[3]]$layers[[6]]$data$label,z$plots[[3]]$layers[[6]]$data$label)
  expect_identical(a$plots[[4]]$layers[[6]]$data$label,a$layout$paths$label)
})

test_that("presentation validates filenames and dimensions before rendering", {
  skip_if_not_installed("ggplot2"); f <- .presentation_fixture()
  expect_error(pls_present_model(f,width=0),"positive finite")
  expect_error(pls_present_model(f,html_file="test.pdf"),"html filename")
  expect_error(pls_present_model(f,pptx_file="test.html"),"pptx filename")
  h <- tempfile(fileext=".html"); writeLines("original",h); on.exit(unlink(h))
  expect_error(pls_present_model(f,html_file=h),"already exists")
  expect_identical(readLines(h),"original")
})

test_that("HTML presentation embeds all stages without remote assets", {
  for(pkg in c("ggplot2","htmltools","base64enc")) skip_if_not_installed(pkg)
  skip_if_not(capabilities("png")); f <- .presentation_fixture(); h <- tempfile(fileext=".html"); on.exit(unlink(h))
  pls_present_model(f,html_file=h,width=7,height=5)
  s <- paste(readLines(h,warn=FALSE),collapse="\n")
  expect_equal(length(regmatches(s,gregexpr("<details",s,fixed=TRUE))[[1]]),3L)
  expect_equal(length(regmatches(s,gregexpr("data:image/png;base64,",s,fixed=TRUE))[[1]]),3L)
  expect_false(grepl('src="https?://',s))
  expect_false(dir.exists(sub("\\.html$","_files",h)))
})

test_that("PowerPoint contains a slide per stage and editable drawing primitives", {
  for(pkg in c("ggplot2","officer","rvg")) skip_if_not_installed(pkg)
  f <- .presentation_fixture(); dest <- tempfile(fileext=".pptx"); td <- tempfile(); dir.create(td)
  on.exit(unlink(c(dest,td),recursive=TRUE))
  pls_present_model(f,pptx_file=dest)
  expect_length(officer::read_pptx(dest),3)
  utils::unzip(dest,files="ppt/slides/slide1.xml",exdir=td)
  xml <- paste(readLines(file.path(td,"ppt/slides/slide1.xml"),warn=FALSE),collapse="")
  expect_true(grepl("<p:sp[ >]",xml))
  expect_false(grepl("<p:pic[ >]",xml))
})
