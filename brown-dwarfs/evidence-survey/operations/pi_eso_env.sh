# Standard compute-node network for public archive queries documented at
# https://docs.hpc.sjtu.edu.cn/transport/faq.html (π 2.0).
export http_proxy=http://proxy.pi.sjtu.edu.cn:3004/
export https_proxy=$http_proxy no_proxy=puppet
export HTTP_PROXY="$http_proxy" HTTPS_PROXY="$https_proxy" NO_PROXY="$no_proxy"
kit=https://ftp.eso.org/pub/dfs/pipelines/instruments/gravity/gravity-kit-1.9.7-8.tar.gz
test_id=GRAVI.2024-06-01T08:39:34.286
dst=$PWD/outputs/eso_public
mkdir -p "$dst"
# Use the compute system's CA bundle if the module's default points to
# an absent file. Always verify the remote peer and the content hash.
if [[ -r /etc/pki/tls/certs/ca-bundle.crt ]];then
    export CURL_CA_BUNDLE=/etc/pki/tls/certs/ca-bundle.crt
    export SSL_CERT_FILE="$CURL_CA_BUNDLE" REQUESTS_CA_BUNDLE="$CURL_CA_BUNDLE"
fi
