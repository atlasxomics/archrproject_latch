FROM 812206152185.dkr.ecr.us-west-2.amazonaws.com/13502_wf_init_archrproject_workflow:0.27.2-cc2abe-wip-9c8f70

RUN mkdir /opt/latch

# Install specific version of numpy
RUN pip install numpy==1.25.2

# Install pip dependencies from `requirements.txt`, pychromvar with chunks
COPY requirements.txt /opt/latch/requirements.txt
RUN pip install --requirement /opt/latch/requirements.txt

RUN pip3 uninstall -y aiobotocore botocore awscli s3transfer
RUN pip3 install awscli

RUN R -e "remotes::install_github('jpmcga/ArchR', ref = '619f75d')"
RUN R -e "BiocManager::install(c('BSgenome.Mmusculus.UCSC.mm39', 'TxDb.Mmusculus.UCSC.mm39.knownGene', 'org.Mm.eg.db'), ask = FALSE, update = FALSE)"
# Custom rn8 (GRCr8, Ensembl 116) BSgenome; UCSC and Bioconductor have none.
RUN R -e "options(timeout = 3600); utils::install.packages('https://github.com/atlasxomics/atx-common/releases/download/rn8-reference-v1.0.0/BSgenome.Rnorvegicus.ATX.rn8_1.0.0.tar.gz', repos = NULL, type = 'source'); stopifnot(requireNamespace('BSgenome.Rnorvegicus.ATX.rn8', quietly = TRUE))"

# Pin compatible plotting packages after other R installs, which can upgrade them.
RUN R -e 'remotes::install_version("ggplot2", version = "3.4.1", repos = "https://cran.r-project.org", upgrade = "never"); remotes::install_version("ggrepel", version = "0.9.6", repos = "https://cran.r-project.org", upgrade = "never")'
# Fail the image build if installation failed or these namespaces cannot coexist.
RUN R -e 'stopifnot(packageVersion("ggplot2") == "3.4.1", packageVersion("ggrepel") == "0.9.6"); library(ggplot2); library(ggrepel); library(ArchR)'

# ArchR LSI uses irlba with scale=NULL. Pin the lockfile version after
# dependency installs to avoid regressions in optional scaling validation.
RUN R -e 'remotes::install_version("irlba", version = "2.3.5.1", repos = "https://cran.r-project.org", upgrade = "never"); stopifnot(packageVersion("irlba") == "2.3.5.1")'
COPY tests/test_lsi_svd.R /opt/latch/test_lsi_svd.R
RUN Rscript --vanilla /opt/latch/test_lsi_svd.R

# Copy output files for Shiny app
COPY getDeviation_ArchR.R /root/getDeviation_ArchR.R

COPY archrproject.Rproj /root/archrproject.Rproj
COPY .renvignore /root/.renvignore

COPY custom_ArchR_genomes_and_annotations /root/custom_ArchR_genomes_and_annotations

# STOP HERE:
# The following lines are needed to ensure your build environement works
# correctly with latch.
RUN python3 -m pip install latch==2.66.3
RUN pip install https://github.com/atlasxomics/atx-common/archive/refs/tags/v0.2.0.tar.gz
RUN python3 -m pip install setuptools==61.0.0

RUN rm -r /root/wf
COPY wf /root/wf
ARG tag
ENV FLYTE_INTERNAL_IMAGE $tag
WORKDIR /root
