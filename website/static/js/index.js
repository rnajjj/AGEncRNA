$(document).ready(function(){
    
    // Iterate over each .iconbox-style1 element
    $('.iconbox-style1').each(function() {
        // Save a reference to the current element
        var $currentIconBox = $(this);
        // Get the content of the h4 tag
        var title = $currentIconBox.find('h4').text();
        // Compute the interaction count
        $.ajax({
            url: '/calculate_interactions/',
            type: 'POST',
            data: {
                'type': title
            },
            beforeSend: function(xhr, settings) {
                // Set the CSRF token header
                xhr.setRequestHeader("X-CSRFToken", $('[name=csrfmiddlewaretoken]').val());
              },
            success: function(data) {
                
                // Update the content of the p tag
                $currentIconBox.find('p.text').text(data.count + ' Interactions');;
            }

        });


        $currentIconBox.click(function() {
            window.location.href = '/browse/?type=' + encodeURIComponent(title); // Navigate to the page
        });
        
    });




});

