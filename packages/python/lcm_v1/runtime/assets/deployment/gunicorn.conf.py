import os

bind = '0.0.0.0:' + os.environ.get('PORT', '8517')
# One worker owns the bounded, ephemeral result cache. Do not increase workers
# without introducing a shared cache and revalidating download isolation.
workers = 1
threads = 2
timeout = 180
graceful_timeout = int(os.environ.get('LCM_GRACEFUL_TIMEOUT', '30'))
keepalive = 5
accesslog = None
errorlog = '-'
capture_output = False
worker_tmp_dir = '/tmp'
control_socket_disable = True
