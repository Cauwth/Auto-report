/**
 * Auto-Report — Main JavaScript
 * Initializes: navigation, tabs, fancybox, DataTables, binder image switcher
 */
jQuery(document).ready(function ($) {

  // ── Sticky Header ──────────────────────────────────────────
  var $header = $('#header');
  var $backToTop = $('.back-to-top');

  $(window).scroll(function () {
    if ($(this).scrollTop() > 100) {
      $backToTop.fadeIn('slow');
      $header.addClass('header-fixed');
    } else {
      $backToTop.fadeOut('slow');
      $header.removeClass('header-fixed');
    }
  });

  // ── Back to Top ────────────────────────────────────────────
  $backToTop.click(function () {
    $('html, body').animate({ scrollTop: 0 }, 800);
    return false;
  });

  // ── Smooth Scroll Navigation ───────────────────────────────
  $('a[href*="#"]:not([href="#"])').on('click', function () {
    if (location.pathname.replace(/^\//, '') === this.pathname.replace(/^\//, '') &&
        location.hostname === this.hostname) {
      var target = $(this.hash);
      if (target.length) {
        var topSpace = $header.length ? $header.outerHeight() + 10 : 10;
        $('html, body').animate({ scrollTop: target.offset().top - topSpace }, 800);
        $('.nav-menu .menu-active').removeClass('menu-active');
        $(this).closest('li').addClass('menu-active');
        return false;
      }
    }
  });

  // ── Mobile Navigation ──────────────────────────────────────
  $('#mobile-nav-toggle').click(function () {
    $('body').toggleClass('mobile-nav-active');
    $('#mobile-nav').slideToggle(200);
  });

  $('#mobile-nav').on('click', 'a', function () {
    if ($('body').hasClass('mobile-nav-active')) {
      $('body').removeClass('mobile-nav-active');
      $('#mobile-nav').slideUp(200);
    }
  });

  // ── Tab Initialization (easyResponsiveTabs) ─────────────────
  // Each tab container has a unique class name in the form "hor_N" to match
  // the easyResponsiveTabs tabidentify pattern used in the proven example.
  $('.tab-container').each(function (i) {
    var $tab = $(this);
    var ns = 'hor_' + i;

    // Add the namespace class to both list and container
    $tab.find('.resp-tabs-list').addClass(ns);
    $tab.find('.resp-tabs-container').addClass(ns);

    // NiceScroll on tab list
    $tab.find('.resp-tabs-list').niceScroll({
      cursoropacitymax: 0.5,
      cursorwidth: '8px'
    });

    // Initialize tabs
    $tab.easyResponsiveTabs({
      type: 'default',
      width: 'auto',
      fit: true,
      closed: false,
      tabidentify: ns
    });
  });

  // ── Fancybox (Image Lightbox) ──────────────────────────────
  $('.img-toggle').fancybox({
    padding: 5,
    margin: 20,
    openEffect: 'fade',
    closeEffect: 'fade',
    nextEffect: 'fade',
    prevEffect: 'fade',
    helpers: {
      title: { type: 'inside' },
      buttons: {}
    },
    afterLoad: function () {
      this.title = $(this.element).find('img').attr('alt') || this.title || '';
    }
  });

  // ── DataTables ─────────────────────────────────────────────
  $('.datatable').each(function () {
    $(this).DataTable({
      paging: true,
      pageLength: 10,
      lengthMenu: [10, 25, 50, -1],
      language: {
        sSearch: '搜索:',
        sLengthMenu: '每页 _MENU_ 条',
        sZeroRecords: '没有匹配结果',
        sInfo: '第 _START_ 至 _END_ 条 / 共 _TOTAL_ 条',
        sInfoEmpty: '第 0 至 0 条 / 共 0 条',
        sInfoFiltered: '(从 _MAX_ 条中过滤)',
        oPaginate: {
          sFirst: '首页',
          sPrevious: '前一页',
          sNext: '后一页',
          sLast: '末页'
        }
      }
    });
  });

  // ── Scroll-spy: highlight nav based on scroll position ──────
  var sections = [];
  $('section[id]').each(function () {
    sections.push({ id: $(this).attr('id'), top: $(this).offset().top });
  });

  $(window).scroll(function () {
    var scrollPos = $(this).scrollTop() + $header.outerHeight() + 50;
    var currentId = '';
    $.each(sections, function (i, sec) {
      if (scrollPos >= sec.top) currentId = sec.id;
    });
    if (currentId) {
      $('.nav-menu .menu-active').removeClass('menu-active');
      $('.nav-menu a[href="#' + currentId + '"]').closest('li').addClass('menu-active');
    }
  });

});
